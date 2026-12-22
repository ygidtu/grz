//! BAM 解析器 + BGZF 压缩流处理 + 容器接入（FormatCodec）。
//!
//! 采用规范 §4.2 的对齐记录布局（核心 32 字节）：
//! `refID i32, pos i32, l_read_name u8, mapq u8, bin u16, n_cigar_op u16, flag u16,
//!  l_seq u32, next_refID i32, next_pos i32, tlen i32`，随后 read_name / cigar / seq(4-bit) / qual(Phred) / tags。
use super::pack_columns;
use super::{unpack_columns, FormatCodec, SectionData, VblockSpan};
use crate::container::FORMAT_BAM;
use crate::error::{GzError, GzResult};
use crate::reference::Reference;
use crate::varint::{pack_delta_i32, unpack_delta_i32};
use flate2::read::DeflateDecoder;
use rayon::prelude::*;
use std::io::{Read, Write};

const SEQ_TABLE: &[u8; 16] = b"=ACMGRSVTWYHKDBN";
const CIGAR_OPS: &[u8] = b"MIDNSHP=X";
pub const BGZF_EOF: &[u8] = &[
    0x1f, 0x8b, 0x08, 0x04, 0x00, 0x00, 0x00, 0x00, 0x00, 0xff, 0x06, 0x00, b'B', b'C', 0x02, 0x00,
    0x1b, 0x00, 0x03, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00,
];

fn crc32(bytes: &[u8]) -> u32 {
    let mut h = crc32fast::Hasher::new();
    h.update(bytes);
    h.finalize()
}

// ------------------------- BGZF -------------------------

/// 解压 BGZF 流（多个 gzip 成员，含 BC 子字段）为原始字节；损坏块返回 [`GzError::Binary`]。
pub fn bgzf_decompress(all: &[u8]) -> GzResult<Vec<u8>> {
    let mut out = Vec::new();
    let mut pos = 0usize;
    while pos < all.len() {
        let (block, next) = bgzf_one_block(all, pos)?;
        out.extend_from_slice(&block);
        pos = next;
    }
    Ok(out)
}

/// 解析一个 BGZF 成员，返回 (解压数据, 下一成员起点)。
fn bgzf_one_block(all: &[u8], pos: usize) -> GzResult<(Vec<u8>, usize)> {
    if all.len() - pos < 12 {
        return Err(GzError::Binary("BGZF 头过短（疑似截断）".into()));
    }
    if all[pos..pos + 3] != [0x1f, 0x8b, 0x08] {
        return Err(GzError::Binary(format!("BGZF 魔数错误 @ {pos}")));
    }
    let flg = all[pos + 3];
    let mut p = pos + 10;
    let mut bsize: Option<usize> = None;
    if flg & 0x04 != 0 {
        if p + 2 > all.len() {
            return Err(GzError::Binary("BGZF XLEN 越界".into()));
        }
        let xlen = u16::from_le_bytes([all[p], all[p + 1]]) as usize;
        let extra = &all[p + 2..p + 2 + xlen];
        let mut e = 0usize;
        while e + 4 <= extra.len() {
            let si = [extra[e], extra[e + 1]];
            let sl = u16::from_le_bytes([extra[e + 2], extra[e + 3]]) as usize;
            if si == *b"BC" && sl == 2 && e + 6 <= extra.len() {
                bsize = Some(u16::from_le_bytes([extra[e + 4], extra[e + 5]]) as usize + 1);
            }
            e += 4 + sl;
        }
        p += 2 + xlen;
    }
    if flg & 0x08 != 0 {
        while p < all.len() && all[p] != 0 {
            p += 1;
        }
        p += 1;
    }
    if flg & 0x10 != 0 {
        while p < all.len() && all[p] != 0 {
            p += 1;
        }
        p += 1;
    }
    if flg & 0x02 != 0 {
        p += 2;
    }
    let deflate_start = p;
    let member_end = match bsize {
        Some(b) => pos + b,
        None => return Err(GzError::Binary("BGZF 缺少 BC 子字段（非标准 BGZF）".into())),
    };
    if member_end > all.len() || member_end < deflate_start + 8 {
        return Err(GzError::Binary(format!("BGZF 块长度异常 @ {pos}")));
    }
    let comp = &all[deflate_start..member_end - 8];
    let trailer = &all[member_end - 8..member_end];
    let mut block = Vec::new();
    DeflateDecoder::new(comp)
        .read_to_end(&mut block)
        .map_err(|e| GzError::Binary(format!("BGZF deflate 解压失败: {e}")))?;
    if crc32(&block) != u32::from_le_bytes(trailer[0..4].try_into().unwrap()) {
        return Err(GzError::Binary(format!("BGZF 块 CRC32 不符 @ {pos}")));
    }
    if block.len() as u32 != u32::from_le_bytes(trailer[4..8].try_into().unwrap()) {
        return Err(GzError::Binary(format!("BGZF 块 ISIZE 不符 @ {pos}")));
    }
    Ok((block, member_end))
}

/// 增量 BGZF 读取器：把 BGZF 字节流解压为原始字节流，供流式处理（峰值内存约一个块）。
pub struct BgzfReader<R: Read> {
    inner: R,
    window: Vec<u8>, // 尚未消费的压缩字节
    plain: Vec<u8>,  // 已解压待输出
    ppos: usize,
    eof: bool,
}

impl<R: Read> BgzfReader<R> {
    pub fn new(inner: R) -> Self {
        BgzfReader { inner, window: Vec::new(), plain: Vec::new(), ppos: 0, eof: false }
    }
    fn fill(&mut self) -> GzResult<()> {
        // 尝试从 window 解出一个完整成员
        if !self.window.is_empty() {
            if let Some((block, next)) = try_block(&self.window)? {
                self.plain.extend_from_slice(&block);
                self.window.drain(..next);
                return Ok(());
            }
        }
        // 需要更多压缩输入
        let mut chunk = [0u8; 1 << 16];
        let n = self.inner.read(&mut chunk).map_err(GzError::Io)?;
        if n == 0 {
            self.eof = true;
            if !self.window.is_empty() {
                return Err(GzError::Binary("BGZF 流提前结束（截断）".into()));
            }
            return Ok(());
        }
        self.window.extend_from_slice(&chunk[..n]);
        Ok(())
    }
}

impl<R: Read> Read for BgzfReader<R> {
    fn read(&mut self, buf: &mut [u8]) -> std::io::Result<usize> {
        loop {
            if self.ppos < self.plain.len() {
                let n = (self.plain.len() - self.ppos).min(buf.len());
                buf[..n].copy_from_slice(&self.plain[self.ppos..self.ppos + n]);
                self.ppos += n;
                if self.ppos == self.plain.len() {
                    self.plain.clear();
                    self.ppos = 0;
                }
                return Ok(n);
            }
            if self.eof {
                return Ok(0);
            }
            self.fill().map_err(std::io::Error::other)?;
        }
    }
}

/// 若 window 含一个完整成员则返回 (解压, 消费字节数)，否则 None（需要更多输入）。
fn try_block(win: &[u8]) -> GzResult<Option<(Vec<u8>, usize)>> {
    if win.is_empty() {
        return Ok(None);
    }
    // 只有当已读到至少 3 字节且明确不是 gzip magic 时才算魔数错误；
    // 头部不足 12 字节属于“需要更多输入”，不能误判为损坏（大文件块边界处常见）。
    if win.len() >= 3 && win[0..3] != [0x1f, 0x8b, 0x08] {
        return Err(GzError::Binary("BGZF 魔数错误".into()));
    }
    if win.len() < 12 {
        return Ok(None);
    }
    let flg = win[3];
    let p = 10usize;
    let mut bsize: Option<usize> = None;
    if flg & 0x04 != 0 {
        if win.len() < p + 2 {
            return Ok(None);
        }
        let xlen = u16::from_le_bytes([win[p], win[p + 1]]) as usize;
        if win.len() < p + 2 + xlen {
            return Ok(None);
        }
        let extra = &win[p + 2..p + 2 + xlen];
        let mut e = 0usize;
        while e + 6 <= extra.len() {
            if [extra[e], extra[e + 1]] == *b"BC" {
                bsize = Some(u16::from_le_bytes([extra[e + 4], extra[e + 5]]) as usize + 1);
            }
            let sl = u16::from_le_bytes([extra[e + 2], extra[e + 3]]) as usize;
            e += 4 + sl;
        }
    }
    let member_end = match bsize {
        Some(b) => b,
        None => return Err(GzError::Binary("BGZF 缺少 BC".into())),
    };
    if win.len() < member_end {
        return Ok(None); // 需要更多输入
    }
    let (block, _) = bgzf_one_block(win, 0)?;
    Ok(Some((block, member_end)))
}

/// BGZF 重压缩级别（libdeflate 1–12）。6 = 与旧 flate2-6 同量级（实测还原体积 +1.7%
/// vs 原文件，优于 genozip 默认 igzip-2 的 +3.5%）；成员已并行压缩（见 decompress_parallel
/// 的 BgzfMember 模式），级别只影响单成员成本，不再串行卡墙钟。
const BGZF_DEFLATE_LEVEL: i32 = 6;

/// BGZF 成员流：按 64 KiB 分块压缩，**不含 EOF**——可按 VBlock 逐块并行生成、
/// 顺序拼接，流尾统一追加一个 [`BGZF_EOF`]（成员相互独立，BGZF 读取器按序消费）。
///
/// 64KiB 分块之间用 rayon 并行（collect 保序 → 字节级不变）：旧实现单 VBlock 内
/// 串行 deflate，rep.bam 解压时该段占关键路径。
pub fn bgzf_members(raw: &[u8]) -> GzResult<Vec<u8>> {
    const MAX_UNC: usize = 0x1_0000;
    if raw.is_empty() {
        let mut out = Vec::new();
        out.extend_from_slice(&deflate_block(&[])?);
        return Ok(out);
    }
    let blocks: Vec<Vec<u8>> = raw.par_chunks(MAX_UNC).map(deflate_block).collect::<GzResult<Vec<_>>>()?;
    let mut out = Vec::with_capacity(blocks.iter().map(|b| b.len()).sum());
    for b in blocks {
        out.extend_from_slice(&b);
    }
    Ok(out)
}

/// 把原始字节压缩为完整 BGZF（成员流 + EOF）。
pub fn bgzf_compress(raw: &[u8]) -> GzResult<Vec<u8>> {
    let mut out = bgzf_members(raw)?;
    out.extend_from_slice(BGZF_EOF);
    Ok(out)
}

fn deflate_block(uncomp: &[u8]) -> GzResult<Vec<u8>> {
    // R3：libdeflate raw deflate（RFC1951）替代 flate2(miniz_oxide)。BGZF 重建在解压
    // 关键路径上串行：实测 flate2-6 ≈ 25MB/s（rep.bam 解压 wall 的 ~96%），libdeflate
    // 同级快 ~6-12×、比率同量级（genozip 默认档 likewise 取速度优先的 igzip level-2）。
    // 输出形状不变：raw deflate 流 + BGZF 成员壳（头/BC/CRC32/ISIZE 手工拼装照旧）。
    // 压缩器与输出缓冲按线程复用（见 container::with_deflate_scratch）：BGZF 成员粒度
    // 只有 64KiB，逐块新建 Compressor 的分配/缺页成本会盖过 deflate 本身。
    let deflated: Vec<u8> = crate::container::with_deflate_scratch(BGZF_DEFLATE_LEVEL, |c, out| {
        let bound = c.deflate_compress_bound(uncomp.len());
        if out.len() < bound {
            out.resize(bound, 0);
        }
        let n = c
            .deflate_compress(uncomp, &mut out[..bound])
            .map_err(|e| GzError::Codec(format!("libdeflate deflate 失败: {e:?}")))?;
        Ok(out[..n].to_vec())
    })?;
    let bsize = 10 + 2 + 6 + deflated.len() + 8;
    let mut m = Vec::with_capacity(bsize);
    m.extend_from_slice(&[0x1f, 0x8b, 0x08, 0x04, 0, 0, 0, 0, 0, 0xff]);
    m.extend_from_slice(&6u16.to_le_bytes());
    m.extend_from_slice(b"BC");
    m.extend_from_slice(&2u16.to_le_bytes());
    m.extend_from_slice(&((bsize - 1) as u16).to_le_bytes());
    m.extend_from_slice(&deflated);
    m.extend_from_slice(&crc32(uncomp).to_le_bytes());
    m.extend_from_slice(&(uncomp.len() as u32).to_le_bytes());
    Ok(m)
}

/// 流式 BGZF 写入器：缓冲原始字节，满 64 KiB 输出一个 gzip 成员；Drop 时写出剩余块 + EOF。
pub struct BgzfWriter<W: Write> {
    inner: W,
    buf: Vec<u8>,
    err: Option<GzError>,
    finished: bool,
}
impl<W: Write> BgzfWriter<W> {
    pub fn new(inner: W) -> Self {
        BgzfWriter { inner, buf: Vec::with_capacity(0x1_0000), err: None, finished: false }
    }
    fn flush_block(&mut self) {
        if self.err.is_some() || self.buf.is_empty() {
            return;
        }
        let take = std::mem::take(&mut self.buf);
        match deflate_block(&take) {
            Ok(m) => {
                if let Err(e) = self.inner.write_all(&m) {
                    self.err = Some(GzError::Io(e));
                }
            }
            Err(e) => self.err = Some(e),
        }
    }
    /// 显式结束：写出剩余块 + EOF（之后 Drop 不再重复写 EOF）。
    pub fn finish(&mut self) -> std::io::Result<()> {
        self.flush_block();
        if let Some(e) = self.err.take() {
            return Err(std::io::Error::other(e.to_string()));
        }
        self.inner.write_all(BGZF_EOF)?;
        self.inner.flush()?;
        self.finished = true;
        Ok(())
    }
}
impl<W: Write> Write for BgzfWriter<W> {
    fn write(&mut self, data: &[u8]) -> std::io::Result<usize> {
        let mut off = 0usize;
        while off < data.len() {
            let space = 0x1_0000usize.saturating_sub(self.buf.len());
            if space == 0 {
                self.flush_block();
                if let Some(e) = &self.err {
                    return Err(std::io::Error::other(e.to_string()));
                }
                continue;
            }
            let n = space.min(data.len() - off);
            self.buf.extend_from_slice(&data[off..off + n]);
            off += n;
        }
        Ok(data.len())
    }
    fn flush(&mut self) -> std::io::Result<()> {
        Ok(())
    }
}
impl<W: Write> Drop for BgzfWriter<W> {
    fn drop(&mut self) {
        if self.finished {
            return;
        }
        self.flush_block();
        let _ = self.inner.write_all(BGZF_EOF);
        let _ = self.inner.flush();
    }
}

// ------------------------- BAM 记录模型 -------------------------

#[derive(Debug, Clone)]
pub struct BamRecord {
    pub read_name: Vec<u8>, // 原始（含结尾 NUL 及对齐填充）
    pub flag: u16,
    pub ref_id: i32,
    pub pos: i32, // 0-based
    pub mapq: u8,
    pub bin: u16,
    pub next_ref_id: i32,
    pub next_pos: i32,
    pub tlen: i32,
    pub cigar: Vec<u32>, // 打包 (len<<4|op)
    pub seq: Vec<u8>,    // ASCII 碱基
    pub seq_pad: u8,     // 末字节低 4 位填充（奇数长度时），保证 4-bit 打包字节级还原
    pub qual: Vec<u8>,   // 原始 Phred（0xFF 表示缺失）
    pub tags: Vec<u8>,   // 原始 tag 字节
}

impl BamRecord {
    pub fn qname(&self) -> &str {
        let end = self.read_name.iter().position(|&b| b == 0).unwrap_or(self.read_name.len());
        std::str::from_utf8(&self.read_name[..end]).unwrap_or("")
    }
    pub fn cigar_ops(&self) -> Vec<(u32, u8)> {
        self.cigar.iter().map(|&c| (c >> 4, (c & 0xf) as u8)).collect()
    }
}

#[derive(Debug, Clone, Default)]
pub struct BamHeader {
    pub text: String,
    pub refs: Vec<(String, u32)>,
}

#[derive(Debug, Clone, Default)]
pub struct BamData {
    pub header: BamHeader,
    pub records: Vec<BamRecord>,
}

// ------------------------- 解析 -------------------------

/// 解析 BAM 头部，返回 (header, 头部占用字节数)。
pub fn parse_bam_header(raw: &[u8]) -> GzResult<(BamHeader, usize)> {
    let mut o = 0usize;
    let take = |o: &mut usize, n: usize| -> GzResult<&[u8]> {
        if *o + n > raw.len() {
            return Err(GzError::Binary("BAM 头读取越界".into()));
        }
        let s = &raw[*o..*o + n];
        *o += n;
        Ok(s)
    };
    if take(&mut o, 4)? != b"BAM\x01" {
        return Err(GzError::Binary("BAM 魔数错误（期望 BAM\\1）".into()));
    }
    let l_text = u32::from_le_bytes(take(&mut o, 4)?.try_into().unwrap()) as usize;
    let text = String::from_utf8_lossy(take(&mut o, l_text)?).to_string();
    let n_ref = u32::from_le_bytes(take(&mut o, 4)?.try_into().unwrap());
    let mut refs = Vec::with_capacity(n_ref as usize);
    for _ in 0..n_ref {
        let ln = u32::from_le_bytes(take(&mut o, 4)?.try_into().unwrap()) as usize;
        let name = String::from_utf8_lossy(take(&mut o, ln)?).trim_end_matches('\0').to_string();
        let lref = u32::from_le_bytes(take(&mut o, 4)?.try_into().unwrap());
        refs.push((name, lref));
    }
    Ok((BamHeader { text, refs }, o))
}

/// 从 `raw[*o..]` 解析一条记录。
fn parse_one_record(raw: &[u8], o: &mut usize) -> GzResult<BamRecord> {
    let take = |o: &mut usize, n: usize| -> GzResult<&[u8]> {
        if *o + n > raw.len() {
            return Err(GzError::Binary("BAM 记录读取越界（截断）".into()));
        }
        let s = &raw[*o..*o + n];
        *o += n;
        Ok(s)
    };
    let block_start = *o;
    let block_size = u32::from_le_bytes(take(o, 4)?.try_into().unwrap()) as usize;
    let rec_end = block_start + 4 + block_size;
    if rec_end > raw.len() {
        return Err(GzError::Binary(format!("BAM block_size 越界: {block_size}")));
    }
    let ref_id = i32::from_le_bytes(take(o, 4)?.try_into().unwrap());
    let pos = i32::from_le_bytes(take(o, 4)?.try_into().unwrap());
    let l_read_name = take(o, 1)?[0] as usize;
    let mapq = take(o, 1)?[0];
    let bin = u16::from_le_bytes(take(o, 2)?.try_into().unwrap());
    let n_cigar = u16::from_le_bytes(take(o, 2)?.try_into().unwrap()) as usize;
    let flag = u16::from_le_bytes(take(o, 2)?.try_into().unwrap());
    let l_seq = u32::from_le_bytes(take(o, 4)?.try_into().unwrap()) as usize;
    let next_ref_id = i32::from_le_bytes(take(o, 4)?.try_into().unwrap());
    let next_pos = i32::from_le_bytes(take(o, 4)?.try_into().unwrap());
    let tlen = i32::from_le_bytes(take(o, 4)?.try_into().unwrap());

    let read_name = take(o, l_read_name)?.to_vec();
    let mut cigar = Vec::with_capacity(n_cigar);
    for _ in 0..n_cigar {
        let c = u32::from_le_bytes(take(o, 4)?.try_into().unwrap());
        if (c & 0xf) as usize >= CIGAR_OPS.len() {
            return Err(GzError::Binary(format!("BAM 非法 CIGAR op: {}", c & 0xf)));
        }
        if c >> 4 == 0 {
            return Err(GzError::Binary("BAM CIGAR 长度为 0".into()));
        }
        cigar.push(c);
    }
    let seq_packed = take(o, l_seq.div_ceil(2))?;
    let mut seq = Vec::with_capacity(l_seq);
    for b in 0..l_seq {
        let byte = seq_packed[b / 2];
        let nib = if b % 2 == 0 { byte >> 4 } else { byte & 0xf };
        seq.push(SEQ_TABLE[nib as usize]);
    }
    // 奇数长度时，末字节低 4 位是填充；保存以保证字节级还原。
    let seq_pad = if l_seq % 2 == 1 { seq_packed[l_seq / 2] & 0xf } else { 0 };
    let qual = take(o, l_seq)?.to_vec();
    let tags_len = rec_end - *o;
    let tags = take(o, tags_len)?.to_vec();
    Ok(BamRecord {
        read_name,
        flag,
        ref_id,
        pos,
        mapq,
        bin,
        next_ref_id,
        next_pos,
        tlen,
        cigar,
        seq,
        seq_pad,
        qual,
        tags,
    })
}

/// 从 BGZF 字节解析整个 BAM。
pub fn parse_bam(bgzf: &[u8]) -> GzResult<BamData> {
    let raw = bgzf_decompress(bgzf)?;
    parse_bam_raw(&raw)
}

/// 从已解压的 BAM 字节解析。
pub fn parse_bam_raw(raw: &[u8]) -> GzResult<BamData> {
    let (header, mut o) = parse_bam_header(raw)?;
    let mut records = Vec::new();
    while o < raw.len() {
        records.push(parse_one_record(raw, &mut o)?);
    }
    Ok(BamData { header, records })
}

// ------------------------- 序列化 -------------------------

pub fn bam_header_to_bytes(h: &BamHeader) -> Vec<u8> {
    let mut out = Vec::new();
    out.extend_from_slice(b"BAM\x01");
    let text = h.text.as_bytes();
    out.extend_from_slice(&(text.len() as u32).to_le_bytes());
    out.extend_from_slice(text);
    out.extend_from_slice(&(h.refs.len() as u32).to_le_bytes());
    for (name, lref) in &h.refs {
        let nb = name.as_bytes();
        out.extend_from_slice(&((nb.len() + 1) as u32).to_le_bytes());
        out.extend_from_slice(nb);
        out.push(0);
        out.extend_from_slice(&lref.to_le_bytes());
    }
    out
}

pub fn bam_record_to_bytes(r: &BamRecord) -> Vec<u8> {
    let seq_packed_len = r.seq.len().div_ceil(2);
    let block_size =
        32 + r.read_name.len() + 4 * r.cigar.len() + seq_packed_len + r.qual.len() + r.tags.len();
    let mut out = Vec::with_capacity(4 + block_size);
    out.extend_from_slice(&(block_size as u32).to_le_bytes());
    out.extend_from_slice(&r.ref_id.to_le_bytes());
    out.extend_from_slice(&r.pos.to_le_bytes());
    out.push(r.read_name.len() as u8);
    out.push(r.mapq);
    out.extend_from_slice(&r.bin.to_le_bytes());
    out.extend_from_slice(&(r.cigar.len() as u16).to_le_bytes());
    out.extend_from_slice(&r.flag.to_le_bytes());
    out.extend_from_slice(&(r.seq.len() as u32).to_le_bytes());
    out.extend_from_slice(&r.next_ref_id.to_le_bytes());
    out.extend_from_slice(&r.next_pos.to_le_bytes());
    out.extend_from_slice(&r.tlen.to_le_bytes());
    out.extend_from_slice(&r.read_name);
    for &c in &r.cigar {
        out.extend_from_slice(&c.to_le_bytes());
    }
    let mut packed = vec![0u8; seq_packed_len];
    for (b, &base) in r.seq.iter().enumerate() {
        let nib = SEQ_TABLE.iter().position(|&c| c == base).unwrap_or(15) as u8;
        if b % 2 == 0 {
            packed[b / 2] |= nib << 4;
        } else {
            packed[b / 2] |= nib;
        }
    }
    // 奇数长度：写入原始填充 nibble，保证 4-bit 打包字节级一致。
    if r.seq.len() % 2 == 1 {
        packed[r.seq.len() / 2] |= r.seq_pad & 0xf;
    }
    out.extend_from_slice(&packed);
    out.extend_from_slice(&r.qual);
    out.extend_from_slice(&r.tags);
    out
}

pub fn bam_to_raw(d: &BamData) -> Vec<u8> {
    let mut out = bam_header_to_bytes(&d.header);
    for r in &d.records {
        out.extend_from_slice(&bam_record_to_bytes(r));
    }
    out
}

pub fn bam_to_bgzf(d: &BamData) -> GzResult<Vec<u8>> {
    bgzf_compress(&bam_to_raw(d))
}

// ------------------------- 容器接入：FormatCodec -------------------------

pub mod bam_section {
    pub const HEADER: u8 = 50;
    pub const READ_NAME: u8 = 51;
    pub const FLAG: u8 = 52;
    pub const REFID: u8 = 53;
    pub const POS: u8 = 54;
    pub const MAPQ: u8 = 55;
    pub const BIN: u8 = 56;
    pub const NEXT_REF: u8 = 57;
    pub const NEXT_POS: u8 = 58;
    pub const TLEN: u8 = 59;
    pub const CIGAR: u8 = 60;
    pub const SEQ: u8 = 61;
    pub const QUAL: u8 = 62;
    pub const TAGS: u8 = 63;
    pub const SEQ_PAD: u8 = 64;
    /// no-ref SEQ 段：4-bit IUPAC 打包。与旧 SEQ 段并存——`from_sections` 按存在与否
    /// 分派（有 SEQ_PACKED 用之，否则回退 SEQ），故兼容旧文件；ART 差分仍走 SEQ。
    /// self-ref 模式下复用为本段的扁平流（仅 unmapped 读；mapped 读恒走参考，见 SEQ_TMPL）。
    pub const SEQ_PACKED: u8 = 65;
    /// READ_NAME 段：变宽 token 模板编码。与旧 READ_NAME 段（pack_columns）并存——
    /// `from_sections` 按存在与否分派，老文件照常解。结构化读名（SRR `<run>.<序号>` 序号
    /// 位宽可变）由此吃上列式红利；不成形的读名回退 pack_columns。
    pub const READ_NAME_TMPL: u8 = 66;
    /// self-ref SEQ 压实参考段：参考图 run（first-read-as-reference，重叠位点只存一次）。
    /// 与 SEQ 段（per-record blob：LIT/MATCH/DELTA）及 SEQ_PACKED 段（扁平流）配套；
    /// `bam_reconstruct` 按本段存在与否分派 self-ref 重建。
    pub const SEQ_TMPL: u8 = 67;
    /// NEXT_POS 段（mate offset 变体）：存 `npos[i] − pos[i]` 而非 NEXT_POS 列差分，
    /// 解码端用 POS 列重建（`npos = pos + off`）。paired 数据中 mate 位置与自身位置强相关，
    /// 列差分把这份相关性打散成大幅摆动（rep.bam 实测 lzma 203K），mate offset 保留之（73K）。
    /// 与 NEXT_POS（列差分）互斥出现、按存在与否分派；老文件只有 NEXT_POS，照常解。
    pub const NEXT_POS_MATE: u8 = 68;
}

/// no-ref SEQ 的 4-bit IUPAC 打包：`[varint count][varint base_len_i]*[4bit 数据]`。
/// 每碱基 4 bit（SEQ_TABLE nibble），2 碱基/字节、高 nibble 在前；每条序列独立补齐到字节边界。
/// base_len 必须单独存：打包长度 ceil(L/2) 无法反推原长 L（奇数长度会丢 1 个 nibble）。
/// 仅适用于纯 IUPAC 序列（BAM 解析保证 seq 逐字节来自 SEQ_TABLE，position 必命中）；
/// ART 差分分支不走这里。
fn pack_seq_4bit(seqs: &[&[u8]]) -> Vec<u8> {
    let mut out = Vec::new();
    crate::varint::write_varint(&mut out, seqs.len() as u64);
    for s in seqs {
        crate::varint::write_varint(&mut out, s.len() as u64);
    }
    for s in seqs {
        let mut acc = 0u8;
        let mut nbits = 0u32;
        for &b in *s {
            let nib = SEQ_TABLE.iter().position(|&c| c == b).unwrap_or(0) as u8;
            acc = (acc << 4) | nib;
            nbits += 4;
            if nbits == 8 {
                out.push(acc);
                acc = 0;
                nbits = 0;
            }
        }
        if nbits > 0 {
            out.push(acc << (8 - nbits));
        }
    }
    out
}

/// [`pack_seq_4bit`] 的逆：按 base_len 从 4-bit 数据还原 ASCII 序列。
fn unpack_seq_4bit(data: &[u8]) -> GzResult<Vec<Vec<u8>>> {
    let mut pos = 0usize;
    let count = crate::varint::read_varint(data, &mut pos)? as usize;
    let mut lens = Vec::with_capacity(count.min(1 << 20));
    for _ in 0..count {
        lens.push(crate::varint::read_varint(data, &mut pos)? as usize);
    }
    let mut seqs = Vec::with_capacity(count);
    for &l in &lens {
        let n_bytes = l.div_ceil(2);
        if pos + n_bytes > data.len() {
            return Err(GzError::InvalidFile("SEQ_PACKED 数据越界".into()));
        }
        let mut seq = Vec::with_capacity(l);
        for k in 0..l {
            let byte = data[pos + k / 2];
            let nib = if k % 2 == 0 { byte >> 4 } else { byte & 0x0f };
            seq.push(SEQ_TABLE[(nib & 0x0f) as usize]);
        }
        pos += n_bytes;
        seqs.push(seq);
    }
    Ok(seqs)
}

// ------------------------- TAGS 段：按 tag 类型分列（T2.1） -------------------------
//
// 动机（实测，rep.bam 78 万条）：整块 blob 内每条记录重复携带 2B tag 名 + 1B 类型字符，
// 且各类型值混杂。按类型分列后：类型元信息只存一份、同列值同质。
// 探针实测（同口径压缩后端）：raw 18.10MB→6.68MB；最优后端 bsc 300,734B→210,556B（−30%），
// 对比现管线实际胜者（bzip2 ~353KB）约 −42%。
//
// 布局（自描述，0xFF 标志位与旧 pack_columns 格式区分，旧文件照常解）：
//   0xFF | varint(K 类型数) | varint(n 记录数) | varint(P 模式数)
//        | P × [varint(L), L × varint(类型idx)]   —— 模式表：记录内 tag 物理顺序序列（去重）
//        | K × [2B tag名, 1B 类型字符, 1B 定长标志(0=变长/1=定长), 定长时 4B LE 长度]
//        | n × varint(模式id)                      —— 模式即存在性，无需单独位图
//        | K 列值：定长列直接拼接；变长列先 varint 长度列、后值拼接
// 记录内 tag 物理顺序不保证跨记录一致（实测 rep.bam），故用模式表表达顺序；
// 任意顺序/重复类型均可无损表达。值不含 2B 名 + 1B 类型头（头在类型元信息存一份，
// 重建时按模式补回）；B 型的值含 subtype 字节。
// 编码侧解析失败（非法值/越界/尾部残缺）或本块无 tag 时回退旧 pack_columns 布局。

const TAGS_SPLIT_MAGIC: u8 = 0xFF;

/// 按 BAM aux 类型字符解析单个值的字节数；返回 None = 不支持/非法（触发回退）。
fn aux_value_len(tc: u8, t: &[u8], p: usize) -> Option<usize> {
    match tc {
        b'c' | b'C' | b'A' => Some(1),
        b's' => Some(2),
        b'S' | b'i' | b'I' | b'f' => Some(4),
        b'H' => Some(2),
        b'Z' => {
            let e = t[p..].iter().position(|&b| b == 0)?;
            Some(e + 1) // 含结尾 \0
        }
        b'B' => {
            if p + 5 > t.len() {
                return None;
            }
            let cnt = u32::from_le_bytes(t[p + 1..p + 5].try_into().ok()?) as usize;
            let elem = match t[p] {
                b'c' | b'C' => 1,
                b's' => 2,
                b'S' | b'i' | b'I' | b'f' => 4,
                _ => return None,
            };
            // subtype(1) + count(4) + 元素
            Some(5 + cnt.checked_mul(elem)?)
        }
        _ => None,
    }
}

/// TAGS 段编码：按 tag 类型分列。无法解析（非法值/越界）时回退 pack_columns。
///
/// 记录内 tag 物理顺序不保证一致（实测 rep.bam：同一类型集在不同记录里顺序不同），
/// 故用"模式表"表达顺序：每种出现过的类型序列去重入表，每记录存模式 id。
/// 模式即存在性（无需单独位图），任意顺序/重复类型都可无损表达。
fn encode_tags_columns(blobs: &[&[u8]]) -> Vec<u8> {
    let legacy = || pack_columns(blobs);
    let mut type_idx: Vec<([u8; 2], u8)> = Vec::new();
    let mut parsed_all: Vec<Vec<(usize, Vec<u8>)>> = Vec::with_capacity(blobs.len());
    for blob in blobs {
        let mut parsed: Vec<(usize, Vec<u8>)> = Vec::new();
        let mut p = 0usize;
        let mut ok = true;
        while p + 3 <= blob.len() {
            let name = [blob[p], blob[p + 1]];
            let tc = blob[p + 2];
            p += 3;
            let Some(vlen) = aux_value_len(tc, blob, p) else {
                ok = false;
                break;
            };
            if p + vlen > blob.len() {
                ok = false;
                break;
            }
            let ti = match type_idx.iter().position(|&(n, c)| n == name && c == tc) {
                Some(i) => i,
                None => {
                    type_idx.push((name, tc));
                    type_idx.len() - 1
                }
            };
            parsed.push((ti, blob[p..p + vlen].to_vec()));
            p += vlen;
        }
        if !ok || p != blob.len() {
            return legacy();
        }
        parsed_all.push(parsed);
    }
    let k = type_idx.len();
    let n = blobs.len();
    if k == 0 {
        return legacy(); // 本块无 tag：旧布局更小
    }
    // 模式表：按记录的类型序列去重（保留首次出现序）
    let mut patterns: Vec<Vec<usize>> = Vec::new();
    let mut pat_ids: Vec<usize> = Vec::with_capacity(n);
    for parsed in &parsed_all {
        let seq: Vec<usize> = parsed.iter().map(|(t, _)| *t).collect();
        let id = match patterns.iter().position(|p| *p == seq) {
            Some(i) => i,
            None => {
                patterns.push(seq);
                patterns.len() - 1
            }
        };
        pat_ids.push(id);
    }
    // 各列值收集（列内按记录出现序）
    let mut vals: Vec<Vec<Vec<u8>>> = vec![Vec::new(); k];
    let mut total = 0usize;
    for parsed in parsed_all {
        for (ti, v) in parsed {
            total += v.len();
            vals[ti].push(v);
        }
    }
    // 定长性收集后统一判定（唯一事实来源 = vals）。
    // 注意：不要在收集循环里边收边收敛——Option 的 None 有"未见过值"与
    // "已判定混合"二义性，混合长度列在末段重复时会把状态重置回 Some(末段长度)，
    // 误判为定长（真实数据实测触发：rep.bam 某 vblock col7 混合 3/6 字节被判 6）。
    let fixed_len: Vec<Option<usize>> = vals
        .iter()
        .map(|col| match col.first() {
            Some(v0) if col.iter().all(|v| v.len() == v0.len()) => Some(v0.len()),
            _ => None,
        })
        .collect();
    let mut out = Vec::with_capacity(total + n + k * 8 + 64);
    // 变长列字典变体：唯一值远少于记录数时存"字典（首现序）+ 逐记录 varint 索引"
    // （rep.bam MD 列实测 raw 1.84M→0.49M、lzma 158K→99K）。定长列已稠密，不做字典。
    // 两变体按 raw 取小（raw 与压缩后正相关；字典仅在唯一值少时 raw 更小，天然自适应）。
    let mut dict_col: Vec<Option<(Vec<Vec<u8>>, Vec<u32>)>> = vec![None; k];
    for i in 0..k {
        if fixed_len[i].is_some() || vals[i].is_empty() {
            continue;
        }
        let mut idx_map: std::collections::HashMap<&[u8], u32> = std::collections::HashMap::new();
        let mut dict: Vec<Vec<u8>> = Vec::new();
        let mut idxs: Vec<u32> = Vec::with_capacity(vals[i].len());
        for v in &vals[i] {
            match idx_map.get(v.as_slice()) {
                Some(&j) => idxs.push(j),
                None => {
                    let j = dict.len() as u32;
                    idx_map.insert(v.as_slice(), j);
                    idxs.push(j);
                    dict.push(v.clone());
                }
            }
        }
        let mut raw_dict = Vec::new();
        crate::varint::write_varint(&mut raw_dict, dict.len() as u64);
        for v in &dict {
            crate::varint::write_varint(&mut raw_dict, v.len() as u64);
            raw_dict.extend_from_slice(v);
        }
        for &j in &idxs {
            crate::varint::write_varint(&mut raw_dict, j as u64);
        }
        let mut raw_varlen = Vec::with_capacity(vals[i].iter().map(|v| v.len() + 1).sum());
        for v in &vals[i] {
            crate::varint::write_varint(&mut raw_varlen, v.len() as u64);
        }
        for v in &vals[i] {
            raw_varlen.extend_from_slice(v);
        }
        if raw_dict.len() < raw_varlen.len() {
            dict_col[i] = Some((dict, idxs));
        }
    }
    // 差值列检测（近重复定长 1B 列）：XM/NM 这类同源计数列实测 99.3% 相等，
    // 第二列存 (v − base) 的 zigzag varint（99.3% 零 → 压后 ~4K vs 直存 ~32K）。
    // 约束：base 列索引 < 差值列（解码两遍序安全）；双方定长 1B、记录数相等；
    // 采样相等率 ≥90% 预筛 + zstd-3 验证（delta 压后更小才切换，防误判）。
    let mut delta_of: Vec<Option<usize>> = vec![None; k];
    {
        for i in 0..k {
            if fixed_len[i] != Some(1) || vals[i].is_empty() {
                continue;
            }
            let mut best: Option<(usize, u32)> = None;
            for j in 0..i {
                if delta_of[j].is_some() || fixed_len[j] != Some(1) {
                    continue;
                }
                if vals[j].len() != vals[i].len() {
                    continue;
                }
                let m = vals[i].len().min(1000);
                let eq = (0..m).filter(|&t| vals[i][t] == vals[j][t]).count();
                if eq * 10 < m * 9 {
                    continue; // 相等率 <90%
                }
                let eq32 = eq as u32;
                if best.map(|(_, e)| eq32 > e).unwrap_or(true) {
                    best = Some((j, eq32));
                }
            }
            if let Some((j, _)) = best {
                let mut direct = Vec::with_capacity(vals[i].len());
                for v in &vals[i] {
                    direct.extend_from_slice(v);
                }
                let mut delt = Vec::with_capacity(vals[i].len());
                for t in 0..vals[i].len() {
                    let d = vals[i][t][0] as i16 - vals[j][t][0] as i16;
                    crate::varint::write_zigzag(&mut delt, d as i64);
                }
                let zl = |b: &[u8]| {
                    zstd::encode_all(std::io::Cursor::new(b), 3).map(|v| v.len()).unwrap_or(usize::MAX)
                };
                if zl(&delt) < zl(&direct) {
                    delta_of[i] = Some(j);
                }
            }
        }
    }
    out.push(TAGS_SPLIT_MAGIC);
    crate::varint::write_varint(&mut out, k as u64);
    crate::varint::write_varint(&mut out, n as u64);
    crate::varint::write_varint(&mut out, patterns.len() as u64);
    for pat in &patterns {
        crate::varint::write_varint(&mut out, pat.len() as u64);
        for &t in pat {
            crate::varint::write_varint(&mut out, t as u64);
        }
    }
    for (i, &(name, tc)) in type_idx.iter().enumerate() {
        out.extend_from_slice(&name);
        out.push(tc);
        if let Some(j) = delta_of[i] {
            out.push(3); // 差值列：值区存 (v − base_j) zigzag varint，base 见列头
            crate::varint::write_varint(&mut out, j as u64);
        } else {
            match fixed_len[i] {
                Some(f) => {
                    // BAM 单记录 ≤64KB、vblock ≤数 MB：f 不可能超 u32；断言记录该不变量
                    debug_assert!(f <= u32::MAX as usize, "TAGS 定长值长度超 u32");
                    out.push(1);
                    out.extend_from_slice(&(f as u32).to_le_bytes());
                }
                None => {
                    if dict_col[i].is_some() {
                        out.push(2); // 字典列
                    } else {
                        out.push(0); // 变长列（长度前缀 + 值）
                    }
                }
            }
        }
    }
    for &id in &pat_ids {
        crate::varint::write_varint(&mut out, id as u64);
    }
    // 直接列（索引序）
    for i in 0..k {
        if delta_of[i].is_some() {
            continue;
        }
        match fixed_len[i] {
            Some(_) => {
                for v in &vals[i] {
                    out.extend_from_slice(v);
                }
            }
            None => {
                if let Some((dict, idxs)) = &dict_col[i] {
                    crate::varint::write_varint(&mut out, dict.len() as u64);
                    for v in dict {
                        crate::varint::write_varint(&mut out, v.len() as u64);
                        out.extend_from_slice(v);
                    }
                    for &j in idxs {
                        crate::varint::write_varint(&mut out, j as u64);
                    }
                } else {
                    for v in &vals[i] {
                        crate::varint::write_varint(&mut out, v.len() as u64);
                    }
                    for v in &vals[i] {
                        out.extend_from_slice(v);
                    }
                }
            }
        }
    }
    // 差值列（索引序；base 索引 < 本列，解码直接列后即可物化）
    for i in 0..k {
        if let Some(j) = delta_of[i] {
            for t in 0..vals[i].len() {
                let d = vals[i][t][0] as i16 - vals[j][t][0] as i16;
                crate::varint::write_zigzag(&mut out, d as i64);
            }
        }
    }
    out
}

/// TAGS 段解码：0xFF 开头 = 分列布局；否则按旧 pack_columns 解（兼容旧文件）。
fn decode_tags_columns(data: &[u8]) -> GzResult<Vec<Vec<u8>>> {
    if data.first() != Some(&TAGS_SPLIT_MAGIC) {
        return unpack_columns(data);
    }
    let mut pos = 1usize;
    let k = crate::varint::read_varint(data, &mut pos)? as usize;
    let n = crate::varint::read_varint(data, &mut pos)? as usize;
    let p = crate::varint::read_varint(data, &mut pos)? as usize;
    if k == 0 {
        return Err(GzError::InvalidFile("TAGS 分列头非法（k=0）".into()));
    }
    // 模式表
    let mut patterns: Vec<Vec<usize>> = Vec::with_capacity(p);
    for _ in 0..p {
        let l = crate::varint::read_varint(data, &mut pos)? as usize;
        let mut seq = Vec::with_capacity(l);
        for _ in 0..l {
            let t = crate::varint::read_varint(data, &mut pos)? as usize;
            if t >= k {
                return Err(GzError::InvalidFile("TAGS 模式引用越界类型".into()));
            }
            seq.push(t);
        }
        patterns.push(seq);
    }
    // 类型元信息
    let mut names: Vec<([u8; 2], u8)> = Vec::with_capacity(k);
    let mut fixed: Vec<Option<usize>> = Vec::with_capacity(k);
    let mut is_dict: Vec<bool> = Vec::with_capacity(k);
    let mut delta_base: Vec<Option<usize>> = Vec::with_capacity(k);
    for ci in 0..k {
        if pos + 4 > data.len() {
            return Err(GzError::InvalidFile("TAGS 分列头越界".into()));
        }
        let mut nm = [0u8; 2];
        nm.copy_from_slice(&data[pos..pos + 2]);
        let tc = data[pos + 2];
        let fl = data[pos + 3];
        pos += 4;
        let f = match fl {
            1 => {
                if pos + 4 > data.len() {
                    return Err(GzError::InvalidFile("TAGS 分列定长越界".into()));
                }
                let f = u32::from_le_bytes(data[pos..pos + 4].try_into().unwrap()) as usize;
                pos += 4;
                Some(f)
            }
            2 => None,
            0 => None,
            3 => None, // 差值列：base 为定长 1B 直接列，本列无需定长信息
            other => return Err(GzError::InvalidFile(format!("TAGS 分列未知列类型 {other}"))),
        };
        if fl == 3 {
            let j = crate::varint::read_varint(data, &mut pos)? as usize;
            // 编码端保证 base 索引 < 差值列（两遍物化序安全）；损坏文件防御
            if j >= ci {
                return Err(GzError::InvalidFile(format!(
                    "TAGS 差值列 base 索引非法 {j}（列 {ci}）"
                )));
            }
            delta_base.push(Some(j));
        } else {
            delta_base.push(None);
        }
        is_dict.push(fl == 2);
        names.push((nm, tc));
        fixed.push(f);
    }
    // 每记录模式 id
    if pos + n > data.len() {
        // 每个 varint id 至少 1 字节
        return Err(GzError::InvalidFile("TAGS 模式 id 区越界".into()));
    }
    let mut ids = vec![0usize; n];
    for id in &mut ids {
        let v = crate::varint::read_varint(data, &mut pos)?;
        if v >= p as u64 {
            return Err(GzError::InvalidFile("TAGS 模式 id 越界".into()));
        }
        *id = v as usize;
    }
    // 各列值数 = 各记录模式中出现次数之和
    let mut col_counts = vec![0usize; k];
    for &id in &ids {
        for &t in &patterns[id] {
            col_counts[t] += 1;
        }
    }
    // 物化各列值（两遍：先直接列 kind 0/1/2，后差值列——差值列数据区在段尾、
    // base 索引 < 差值列，第一遍后 base 已可物化）
    let mut cols: Vec<Vec<Vec<u8>>> = Vec::with_capacity(k);
    for j in 0..k {
        if delta_base[j].is_some() {
            cols.push(Vec::new()); // 占位，第二遍填
            continue;
        }
        let mut col = Vec::with_capacity(col_counts[j]);
        if is_dict[j] {
            let nd = crate::varint::read_varint(data, &mut pos)? as usize;
            let mut dict: Vec<&[u8]> = Vec::with_capacity(nd.min(1 << 20));
            for _ in 0..nd {
                let l = crate::varint::read_varint(data, &mut pos)? as usize;
                if pos + l > data.len() {
                    return Err(GzError::InvalidFile("TAGS 字典列越界".into()));
                }
                dict.push(&data[pos..pos + l]);
                pos += l;
            }
            for _ in 0..col_counts[j] {
                let di = crate::varint::read_varint(data, &mut pos)? as usize;
                let Some(&v) = dict.get(di) else {
                    return Err(GzError::InvalidFile(format!(
                        "TAGS 字典索引越界: {di} >= {}",
                        dict.len()
                    )));
                };
                col.push(v.to_vec());
            }
        } else {
            match fixed[j] {
                Some(f) => {
                    if pos + col_counts[j].saturating_mul(f) > data.len() {
                        return Err(GzError::InvalidFile("TAGS 定长列越界".into()));
                    }
                    for _ in 0..col_counts[j] {
                        col.push(data[pos..pos + f].to_vec());
                        pos += f;
                    }
                }
                None => {
                    let mut lens = Vec::with_capacity(col_counts[j]);
                    for _ in 0..col_counts[j] {
                        lens.push(crate::varint::read_varint(data, &mut pos)? as usize);
                    }
                    let total = lens
                        .iter()
                        .try_fold(0usize, |a, &b| a.checked_add(b))
                        .ok_or_else(|| GzError::InvalidFile("TAGS 变长列长度和溢出".into()))?;
                    if pos + total > data.len() {
                        return Err(GzError::InvalidFile("TAGS 变长列越界".into()));
                    }
                    for &l in &lens {
                        col.push(data[pos..pos + l].to_vec());
                        pos += l;
                    }
                }
            }
        }
        cols.push(col);
    }
    // 差值列物化：v[t] = base[t] + delta[t]（base 为定长 1B 直接列）
    for j in 0..k {
        if let Some(b) = delta_base[j] {
            if cols[b].len() != col_counts[j] {
                return Err(GzError::InvalidFile("TAGS 差值列 base 计数不符".into()));
            }
            let mut col = Vec::with_capacity(col_counts[j]);
            for t in 0..col_counts[j] {
                let d = crate::varint::read_zigzag(data, &mut pos)?;
                let bv = &cols[b][t];
                if bv.len() != 1 {
                    return Err(GzError::InvalidFile("TAGS 差值列 base 值非 1 字节".into()));
                }
                let v = bv[0] as i32 + d as i32;
                if v < 0 || v > 255 {
                    return Err(GzError::InvalidFile("TAGS 差值列还原值越界".into()));
                }
                col.push(vec![v as u8]);
            }
            cols[j] = col;
        }
    }
    // 按模式重建每条记录 blob：tag 头（2B 名 + 1B 类型）+ 值，顺序 = 记录内物理顺序
    let mut cursors = vec![0usize; k];
    let mut out: Vec<Vec<u8>> = Vec::with_capacity(n);
    for i in 0..n {
        let mut blob: Vec<u8> = Vec::new();
        for &t in &patterns[ids[i]] {
            let (nm, tc) = names[t];
            blob.extend_from_slice(&nm);
            blob.push(tc);
            blob.extend_from_slice(&cols[t][cursors[t]]);
            cursors[t] += 1;
        }
        out.push(blob);
    }
    Ok(out)
}

pub struct Bam;

/// 扫描 BAM 原始字节流中的记录边界，切出一个 VBlock。
fn bam_scan(buf: &[u8], max_bytes: usize, final_chunk: bool) -> GzResult<VblockSpan> {
    let start_has_header = buf.starts_with(b"BAM\x01");
    let o0 = if start_has_header {
        let (_, hl) = parse_bam_header(buf)?;
        hl
    } else {
        0usize
    };
    let mut o = o0;
    let mut records = 0usize;
    let mut block_full = false;
    while o + 4 <= buf.len() {
        let bs = u32::from_le_bytes(buf[o..o + 4].try_into().unwrap()) as usize;
        if o + 4 + bs > buf.len() {
            if final_chunk {
                return Err(GzError::Binary("BAM 末尾记录不完整（疑似损坏）".into()));
            }
            // 记录不完整：需要更多输入（而非把已累积的部分当成一个 VBlock）
            return Ok(VblockSpan { bytes: 0, records: 0 });
        }
        if records > 0 && o + 4 + bs > max_bytes {
            block_full = true;
            break;
        }
        o += 4 + bs;
        records += 1;
    }
    // 块满 → 在记录边界收尾。必须返回 span：否则调用方永不消费缓冲，
    // 缓冲无限增长、重复扫描（历史 bug：BAM 压缩 100% CPU 死循环）。
    if block_full {
        return Ok(VblockSpan { bytes: o, records });
    }
    // 循环自然退出（缓冲剩余 <4 字节，放不下一个 block_size 前缀）：
    // 非末尾 → 需要更多输入；末尾 → 收尾（残片场景由 final_chunk 分支处理）
    if !final_chunk {
        return Ok(VblockSpan { bytes: 0, records: 0 });
    }
    Ok(VblockSpan { bytes: o, records })
}

/// 共享重建（Bam 与 BamSelfRef 共用）：SEQ 段按存在与否分派——
/// SEQ_TMPL（self-ref 模板库+差分 blob）/ SEQ_PACKED（4bit）/ SEQ（旧 ASCII）。
/// 解压端按 format_id 选 Bam，其 from_sections 经此检测 SEQ_TMPL 分派，故 self-ref 文件无需外部参考即解。
fn bam_reconstruct(sections: &[SectionData]) -> GzResult<Vec<u8>> {
    let get = |kind: u8| -> &[u8] {
        sections.iter().find(|s| s.kind == kind).map(|s| s.data.as_slice()).unwrap_or(&[])
    };
    let mut out = Vec::new();
    if let Some(h) = sections.iter().find(|s| s.kind == bam_section::HEADER) {
        out.extend_from_slice(&h.data);
    }
    let rn = decode_read_names(sections)?;
    let n = rn.len();
    let cig = unpack_columns(get(bam_section::CIGAR))?;
    let qual = unpack_columns(get(bam_section::QUAL))?;
    let tags = decode_tags_columns(get(bam_section::TAGS))?;
    let flag = get(bam_section::FLAG);
    let mapq = get(bam_section::MAPQ);
    let bin = get(bam_section::BIN);
    let tlen = get(bam_section::TLEN);
    let pad = get(bam_section::SEQ_PAD);
    let refid = unpack_delta_i32(get(bam_section::REFID))?;
    let pos = unpack_delta_i32(get(bam_section::POS))?;
    let nref = unpack_delta_i32(get(bam_section::NEXT_REF))?;
    // NEXT_POS：mate offset 段（kind 68，用 POS 列重建）优先；老文件只有列差分（kind 58）
    let npos = if let Some(m) = sections.iter().find(|s| s.kind == bam_section::NEXT_POS_MATE) {
        unpack_mate_offset(&m.data, &pos)?
    } else {
        unpack_delta_i32(get(bam_section::NEXT_POS))?
    };
    // SEQ：self-ref（SEQ_TMPL 模板库 + blob + SEQ_PACKED 扁平流）| 4bit 打包（SEQ_PACKED）| 旧 ASCII（SEQ）
    let seq = if let Some(tmpl) = sections.iter().find(|s| s.kind == bam_section::SEQ_TMPL) {
        let blobs = unpack_columns(get(bam_section::SEQ))?;
        // self-ref blob 不存 len → 每读长度从 CIGAR 推（query-consuming op 和 = seq 长）
        let qlens: Vec<usize> = cig
            .iter()
            .map(|c| {
                cigar_qlen(c.chunks_exact(4).map(|ch| u32::from_le_bytes(ch.try_into().unwrap())))
            })
            .collect();
        selfref_decode(
            &tmpl.data,
            &blobs,
            get(bam_section::SEQ_PACKED),
            flag,
            &refid,
            &pos,
            &qlens,
        )?
    } else if let Some(sp) = sections.iter().find(|s| s.kind == bam_section::SEQ_PACKED) {
        unpack_seq_4bit(&sp.data)?
    } else {
        unpack_columns(get(bam_section::SEQ))?
    };
    for i in 0..n {
        let r = BamRecord {
            read_name: rn[i].clone(),
            flag: u16::from_le_bytes(flag[i * 2..i * 2 + 2].try_into().unwrap()),
            ref_id: refid[i],
            pos: pos[i],
            mapq: mapq[i],
            bin: u16::from_le_bytes(bin[i * 2..i * 2 + 2].try_into().unwrap()),
            next_ref_id: nref[i],
            next_pos: npos[i],
            tlen: i32::from_le_bytes(tlen[i * 4..i * 4 + 4].try_into().unwrap()),
            cigar: cig[i]
                .chunks_exact(4)
                .map(|c| u32::from_le_bytes(c.try_into().unwrap()))
                .collect(),
            seq: seq[i].clone(),
            seq_pad: pad.get(i).copied().unwrap_or(0),
            qual: qual[i].clone(),
            tags: tags[i].clone(),
        };
        out.extend_from_slice(&bam_record_to_bytes(&r));
    }
    Ok(out)
}

/// 数据自建参考（self-ref）BAM 编解码器：SEQ 走 per-VBlock 模板库（first-read-as-reference，单遍）
/// + per-record 差分（MATCH/DELTA/LIT），**无需外部基因组**。压缩端 BAM 无外部参考时**默认**选用；
/// 解压端复用 [`Bam`]（bam_reconstruct 检测 SEQ_TMPL 分派，故无需特殊选择）。
pub struct BamSelfRef;
impl FormatCodec for BamSelfRef {
    fn format_id(&self) -> u8 {
        FORMAT_BAM
    }
    fn name(&self) -> &'static str {
        "BAM(self-ref)"
    }
    fn scan_vblock(&self, buf: &[u8], max_bytes: usize, final_chunk: bool) -> GzResult<VblockSpan> {
        bam_scan(buf, max_bytes, final_chunk)
    }
    fn to_sections(&self, raw: &[u8]) -> GzResult<Vec<SectionData>> {
        bam_sections(raw, None, true)
    }
    fn from_sections(&self, sections: &[SectionData]) -> GzResult<Vec<u8>> {
        bam_reconstruct(sections)
    }
}

impl FormatCodec for Bam {
    fn format_id(&self) -> u8 {
        FORMAT_BAM
    }
    fn name(&self) -> &'static str {
        "BAM"
    }
    fn scan_vblock(&self, buf: &[u8], max_bytes: usize, final_chunk: bool) -> GzResult<VblockSpan> {
        bam_scan(buf, max_bytes, final_chunk)
    }

    fn to_sections(&self, raw: &[u8]) -> GzResult<Vec<SectionData>> {
        bam_sections(raw, None, false)
    }

    fn from_sections(&self, sections: &[SectionData]) -> GzResult<Vec<u8>> {
        bam_reconstruct(sections)
    }
}

/// NEXT_POS mate offset 编码：`varint(n) + n × zigzag(npos[i] − pos[i])`（i64 差防溢出）。
/// 解码端 [`unpack_mate_offset`] 用 POS 列重建。对 npos=−1（mate 未定位）同样成立：
/// off = −1−pos，重建 npos = pos + off = −1，无需特例。
fn pack_mate_offset(pos: &[i32], npos: &[i32]) -> Vec<u8> {
    let mut out = Vec::new();
    crate::varint::write_varint(&mut out, npos.len() as u64);
    for i in 0..npos.len() {
        crate::varint::write_zigzag(&mut out, npos[i] as i64 - pos[i] as i64);
    }
    out
}

/// [`pack_mate_offset`] 的逆：`npos[i] = pos[i] + off[i]`。
fn unpack_mate_offset(data: &[u8], pos: &[i32]) -> GzResult<Vec<i32>> {
    let mut p = 0usize;
    let n = crate::varint::read_varint(data, &mut p)? as usize;
    if n > pos.len() {
        return Err(GzError::InvalidFile(format!(
            "NEXT_POS mate offset 计数越界: {n} > {}",
            pos.len()
        )));
    }
    let mut out = Vec::with_capacity(n.min(1 << 20));
    for i in 0..n {
        let off = crate::varint::read_zigzag(data, &mut p)?;
        out.push((pos[i] as i64 + off) as i32);
    }
    Ok(out)
}

/// READ_NAME 编解码：优先变宽 token 模板（SRR `<run>.<序号>` 这类序号位宽可变的结构化读名），
/// 不成形则回退 pack_columns。Bam 与 BamWithRef 共用（读名与参考无关）。
fn encode_read_names(rn: &[&[u8]]) -> (u8, Vec<u8>) {
    let pc = pack_columns(rn);
    if let Some(tmpl) = crate::parse::fastq::encode_names_varwide(rn) {
        if tmpl.len() < pc.len() {
            return (bam_section::READ_NAME_TMPL, tmpl);
        }
    }
    (bam_section::READ_NAME, pc)
}

/// [`encode_read_names`] 的逆：按段类型分派；老文件（READ_NAME=pack_columns）走原路径。
fn decode_read_names(sections: &[SectionData]) -> GzResult<Vec<Vec<u8>>> {
    if let Some(tmpl) = sections.iter().find(|s| s.kind == bam_section::READ_NAME_TMPL) {
        crate::parse::fastq::decode_names_varwide(&tmpl.data)
    } else {
        let data = sections
            .iter()
            .find(|s| s.kind == bam_section::READ_NAME)
            .map(|s| s.data.as_slice())
            .unwrap_or(&[]);
        unpack_columns(data)
    }
}

// ------------------------- ART 参考差分编码 -------------------------

/// 单次解析的列式转置 + 可选 ART 参考差分编码（BAM 压缩性能关键路径）。
///
/// `reference=Some` 时 SEQ 段存 ART 差分 blob（[`art_blob`] 单趟就地错配，
/// 与解析同循环完成）；其余 section 与普通 [`Bam::to_sections`] 完全一致。
/// 旧实现为"Bam::to_sections + 全量重解析 + 逐记录物化期望向量"三重开销，
/// 本函数将其融合为单趟——blob 字节与旧实现逐一相同（对账测试保证）。
fn bam_sections(
    raw: &[u8],
    reference: Option<&Reference>,
    selfref: bool,
) -> GzResult<Vec<SectionData>> {
    let mut secs = Vec::new();
    let o0 = if raw.starts_with(b"BAM\x01") {
        let (h, hl) = parse_bam_header(raw)?;
        secs.push(SectionData { kind: bam_section::HEADER, data: bam_header_to_bytes(&h) });
        hl
    } else {
        0usize
    };
    let mut recs = Vec::new();
    // ART 模式：blob 与解析同循环生成（免第二次全量重解析）；
    // scratch 跨记录复用错配列表（免逐记录堆分配）。
    let mut art: Option<Vec<Vec<u8>>> = reference.map(|_| Vec::new());
    let mut scratch: Vec<(u32, u8)> = Vec::new();
    let mut o = o0;
    while o < raw.len() {
        let r = parse_one_record(raw, &mut o)?;
        if let (Some(art), Some(reference)) = (art.as_mut(), reference) {
            art.push(art_blob(&r, reference, &mut scratch));
        }
        recs.push(r);
    }
    let mut flag = Vec::new();
    let mut mapq = Vec::new();
    let mut bin = Vec::new();
    let mut tlen = Vec::new();
    let mut refid_v = Vec::new();
    let mut pos_v = Vec::new();
    let mut nref_v = Vec::new();
    let mut npos_v = Vec::new();
    let mut rn: Vec<&[u8]> = Vec::new();
    let mut cig: Vec<Vec<u8>> = Vec::new();
    let mut seq: Vec<&[u8]> = Vec::new();
    let mut qual: Vec<&[u8]> = Vec::new();
    let mut tags: Vec<&[u8]> = Vec::new();
    let mut pad: Vec<u8> = Vec::new();
    for r in &recs {
        flag.extend_from_slice(&r.flag.to_le_bytes());
        mapq.push(r.mapq);
        bin.extend_from_slice(&r.bin.to_le_bytes());
        tlen.extend_from_slice(&r.tlen.to_le_bytes());
        refid_v.push(r.ref_id);
        pos_v.push(r.pos);
        nref_v.push(r.next_ref_id);
        npos_v.push(r.next_pos);
        rn.push(&r.read_name);
        let mut cb = Vec::with_capacity(r.cigar.len() * 4);
        for &c in &r.cigar {
            cb.extend_from_slice(&c.to_le_bytes());
        }
        cig.push(cb);
        if art.is_none() && !selfref {
            seq.push(&r.seq);
        }
        qual.push(&r.qual);
        tags.push(&r.tags);
        pad.push(r.seq_pad & 0xf);
    }
    let cig_refs: Vec<&[u8]> = cig.iter().map(|v| v.as_slice()).collect();
    // SEQ 段：ART 差分 blob / self-ref（模板库 + blob + 扁平流）/ no-ref 4-bit 打包
    let (seq_kind, seq_data, tmpl_data, flat_data) = if let Some(blobs) = art.as_ref() {
        let blob_refs: Vec<&[u8]> = blobs.iter().map(|v| v.as_slice()).collect();
        (bam_section::SEQ, pack_columns(&blob_refs), None, None)
    } else if selfref {
        let (tmpl, blobs, flat) = selfref_encode(&recs);
        let blob_refs: Vec<&[u8]> = blobs.iter().map(|v| v.as_slice()).collect();
        (bam_section::SEQ, pack_columns(&blob_refs), Some(tmpl), Some(flat))
    } else {
        (bam_section::SEQ_PACKED, pack_seq_4bit(&seq), None, None)
    };
    secs.push(SectionData { kind: bam_section::FLAG, data: flag });
    secs.push(SectionData { kind: bam_section::REFID, data: pack_delta_i32(&refid_v) });
    secs.push(SectionData { kind: bam_section::POS, data: pack_delta_i32(&pos_v) });
    secs.push(SectionData { kind: bam_section::MAPQ, data: mapq });
    secs.push(SectionData { kind: bam_section::BIN, data: bin });
    secs.push(SectionData { kind: bam_section::NEXT_REF, data: pack_delta_i32(&nref_v) });
    // NEXT_POS 两候选压后取小（lzma-6 作代理度量；列小、试探开销可忽略）：
    //   列差分（kind 58，旧格式）——NEXT_POS 列本身平滑时优
    //   mate offset（kind 68）——paired 数据 mate 位置与 POS 强相关时优（rep.bam 实测 2.8×）
    {
        let legacy = pack_delta_i32(&npos_v);
        let mate = pack_mate_offset(&pos_v, &npos_v);
        let lz = crate::compress::Compressor::Lzma;
        let pick_mate = match (lz.encode(&legacy, 6), lz.encode(&mate, 6)) {
            (Ok(a), Ok(b)) => b.len() < a.len(),
            _ => false,
        };
        if pick_mate {
            secs.push(SectionData { kind: bam_section::NEXT_POS_MATE, data: mate });
        } else {
            secs.push(SectionData { kind: bam_section::NEXT_POS, data: legacy });
        }
    }
    secs.push(SectionData { kind: bam_section::TLEN, data: tlen });
    let (rn_kind, rn_data) = encode_read_names(&rn);
    secs.push(SectionData { kind: rn_kind, data: rn_data });
    secs.push(SectionData { kind: bam_section::CIGAR, data: pack_columns(&cig_refs) });
    secs.push(SectionData { kind: seq_kind, data: seq_data });
    if let Some(tmpl) = tmpl_data {
        secs.push(SectionData { kind: bam_section::SEQ_TMPL, data: tmpl });
    }
    if let Some(flat) = flat_data {
        // self-ref 扁平流（unmapped + 长度不符）复用 SEQ_PACKED 段类型：与 no-ref 的
        // 全序列 SEQ_PACKED 按 SEQ_TMPL 存在与否区分分派，互不歧义。
        secs.push(SectionData { kind: bam_section::SEQ_PACKED, data: flat });
    }
    secs.push(SectionData { kind: bam_section::QUAL, data: pack_columns(&qual) });
    secs.push(SectionData { kind: bam_section::TAGS, data: encode_tags_columns(&tags) });
    secs.push(SectionData { kind: bam_section::SEQ_PAD, data: pad });
    Ok(secs)
}

/// 单趟 ART 编码：CIGAR 游走时直接比对参考碱基与读碱基，只收集错配位置——
/// 不物化期望向量（旧 expected_bases 路径每条记录一次 Vec 堆分配 + 两遍扫描）。
///
/// 语义与旧 encode_seq_art 逐字节一致：
/// - M/=/X：read[i] != 参考碱基 → 错配；参考越界/缺失 → 恒错配（EXP_SENT 语义，
///   解包的 ASCII 序列不可能等于 0xFF 哨兵，两种实现判定相同）；
/// - I/S：读碱基全计错配（EXP_SENT）；D/N：不消费 read；
/// - 未比对 / contig 缺失 / CIGAR 查询长 ≠ seq 长 → 字面回退（mode 0）。
fn art_blob(rec: &BamRecord, reference: &Reference, scratch: &mut Vec<(u32, u8)>) -> Vec<u8> {
    let mut qlen = 0usize;
    for &c in &rec.cigar {
        if matches!((c & 0xf) as u8, 0 | 1 | 4 | 7 | 8) {
            qlen += (c >> 4) as usize;
        }
    }
    if rec.ref_id < 0 || rec.ref_id as usize >= reference.len() || qlen != rec.seq.len() {
        let mut e = Vec::with_capacity(rec.seq.len() + 8);
        e.push(0u8);
        crate::varint::write_varint(&mut e, rec.seq.len() as u64);
        e.extend_from_slice(&rec.seq);
        e.push(rec.seq_pad & 0xf);
        return e;
    }
    let contig = rec.ref_id as usize;
    scratch.clear();
    let mut ref_pos = rec.pos as i64;
    let mut read_idx = 0usize;
    for &c in &rec.cigar {
        let len = (c >> 4) as i64;
        match (c & 0xf) as u8 {
            0 | 7 | 8 => {
                for k in 0..len {
                    let rp = ref_pos + k;
                    let exp = if rp >= 0 { reference.base(contig, rp as usize) } else { None };
                    if exp.map_or(true, |e| rec.seq[read_idx] != e) {
                        scratch.push((read_idx as u32, rec.seq[read_idx]));
                    }
                    read_idx += 1;
                }
                ref_pos += len;
            }
            1 | 4 => {
                for _ in 0..len {
                    scratch.push((read_idx as u32, rec.seq[read_idx]));
                    read_idx += 1;
                }
            }
            2 | 3 => ref_pos += len, // D/N：不消费 read
            _ => {}
        }
    }
    debug_assert_eq!(read_idx, qlen);
    let mut e = Vec::with_capacity(8 + scratch.len() * 2);
    e.push(1u8);
    crate::varint::write_varint(&mut e, rec.seq.len() as u64);
    e.push(rec.seq_pad & 0xf);
    crate::varint::write_varint(&mut e, scratch.len() as u64);
    for &(i, b) in scratch.iter() {
        crate::varint::write_varint(&mut e, i as u64);
        e.push(b);
    }
    e
}

/// 期望碱基哨兵：该读位置不对齐参考（插入/软剪），必须显式存储。
const EXP_SENT: u8 = 0xFF;

/// 计算每条读碱基对应的“参考期望值”（M/=/X 取参考碱基；I/S 取哨兵）。
/// 若记录未比对或参考缺该 contig，返回 None（回退为字面存储）。
fn expected_bases(rec: &BamRecord, reference: &Reference) -> Option<Vec<u8>> {
    if rec.ref_id < 0 {
        return None;
    }
    let contig = rec.ref_id as usize;
    if contig >= reference.len() {
        return None;
    }
    // 期望长度 = CIGAR 消费查询碱基的总数（与 l_seq 一致；不依赖 rec.seq）。
    let qlen: usize = rec
        .cigar
        .iter()
        .filter(|&c| matches!((c & 0xf) as u8, 0 | 1 | 4 | 7 | 8))
        .map(|&c| (c >> 4) as usize)
        .sum();
    let mut expected = vec![EXP_SENT; qlen];
    let mut ref_pos = rec.pos as i64;
    let mut read_idx = 0usize;
    for &c in &rec.cigar {
        let len = (c >> 4) as i64;
        let op = (c & 0xf) as u8;
        match op {
            0 | 7 | 8 => {
                for k in 0..len {
                    if read_idx < expected.len() {
                        let rp = ref_pos + k;
                        expected[read_idx] = if rp >= 0 {
                            reference.base(contig, rp as usize).unwrap_or(EXP_SENT)
                        } else {
                            EXP_SENT
                        };
                        read_idx += 1;
                    }
                }
                ref_pos += len;
            }
            1 | 4 => {
                for _ in 0..len {
                    if read_idx < expected.len() {
                        expected[read_idx] = EXP_SENT;
                        read_idx += 1;
                    }
                }
            }
            2 | 3 => {
                ref_pos += len;
            }
            _ => {}
        }
    }
    Some(expected)
}

/// 从 ART 差分还原 ascii 序列与填充。
fn decode_seq_art(
    blob: &[u8],
    rec_partial: &BamRecord,
    reference: &Reference,
) -> GzResult<(Vec<u8>, u8)> {
    if blob.is_empty() {
        return Err(GzError::Binary("SEQ ART 数据为空".into()));
    }
    let mut pos = 0usize;
    let mode = blob[pos];
    pos += 1;
    let l_seq = crate::varint::read_varint(blob, &mut pos)? as usize;
    if mode == 0 {
        if pos + l_seq + 1 > blob.len() {
            return Err(GzError::Binary("SEQ 字面数据越界".into()));
        }
        let seq = blob[pos..pos + l_seq].to_vec();
        pos += l_seq;
        let pad = blob[pos];
        Ok((seq, pad))
    } else {
        let pad = *blob.get(pos).ok_or(GzError::Binary("SEQ pad 越界".into()))?;
        pos += 1;
        let nmis = crate::varint::read_varint(blob, &mut pos)? as usize;
        let exp = expected_bases(rec_partial, reference)
            .ok_or_else(|| GzError::Binary("ART 解码缺少可用参考".into()))?;
        if exp.len() != l_seq {
            return Err(GzError::Binary("ART 期望长度与 l_seq 不符".into()));
        }
        let mut seq = exp.clone();
        for _ in 0..nmis {
            let idx = crate::varint::read_varint(blob, &mut pos)? as usize;
            let b = *blob.get(pos).ok_or(GzError::Binary("SEQ 错配碱基越界".into()))?;
            pos += 1;
            if idx >= l_seq {
                return Err(GzError::Binary("SEQ 错配索引越界".into()));
            }
            seq[idx] = b;
        }
        Ok((seq, pad))
    }
}

// ------------------------- 数据自建参考（self-ref）SEQ 编码 -------------------------
//
// 动机（rep.bam 实测，探针 scripts/probes/bam_sep_pervb.py）：genozip 对 mapped 读走"内建参考+失配"
// （REF_INTERNAL，单遍 first-read-as-reference，源码 sam_seq.c:601-633），mapped SEQ ~0.11 b/bp；
// grz 现状存全序列 ~0.24 b/bp（子集实测 1,053,588B / 35.1M）。这是 BAM 序列差距主因。
//
// R3 压实参考 + CIGAR 推长度 + 共识参考（rep.bam 实测；参考段 comp 642K→417K→bsc 394K）：
//   - 参考图（共识）：逐位点对覆盖读投票取多数碱基（first-wins 单读样本会被测序错误
//     污染；多数票洗掉错误 → 参考 ≈ 真实参考，blob 失配 525K→127K），重叠位点只存一次；
//     存为合并连续 run（SEQ_TMPL 段：varint(n) + n×[varint ref_id, varint start, varint len]
//     + 拼接 seq）。实测参考 recon 12.68M→1.57M（重叠去重 8×）。
//   - per-record blob（SEQ 段）：长度**不存**——解码端从 CIGAR 推（cigar_qlen == seq 长，
//     编码端校验、否则回退 LIT；同 art_blob 口径）：
//       SR_LIT   [0]                          seq 入扁平流（unmapped / qlen≠seq 长）
//       SR_MATCH [1]                          seq == 参考 span
//       SR_DELTA [2][varint nmis][(varint idx, base)×nmis]  等长失配表
//   - 扁平流 SEQ_PACKED 段：unmapped 读序列（pack_seq_4bit）。mapped 读不再入扁平流。
//   - 解码端从参考段重建参考图，逐读按 CIGAR 推长得参考 span + 套失配。
//
// 已知次优：投票忽略 CIGAR（indel 读的碱基涂到 pos+i 而非真实参考位点）；rep.bam indel 读
//   仅 0.34%，影响有限。共识参考使 MD/NM 类 tag 的参考推导成为可能（genozip MD 段 508B
//   即此能力），属后续方向。
// 路线：共识参考（已落地）→ TAGS 参考推导（MD/NM，需验证机制）→ 质量/扁平流编解码器层。

const SR_LIT: u8 = 0;
const SR_MATCH: u8 = 1;
const SR_DELTA: u8 = 2;

/// CIGAR query-consuming 长度（M/I/S/=/X 各 op 长度和）= l_seq = seq 长。同 art_blob 的 qlen 口径。
/// self-ref 解码端由此从 CIGAR 推每读长度（blob 不存 len；rep.bam 实测省 ~54K，blob 374K→320K）。
fn cigar_qlen(cigar: impl Iterator<Item = u32>) -> usize {
    cigar.filter(|&c| matches!(c & 0xf, 0 | 1 | 4 | 7 | 8)).map(|c| (c >> 4) as usize).sum()
}

/// R3 压实参考编码：返回 (参考段, per-record blob, 扁平流 4bit)。
/// 参考 = 共识参考：按位点对覆盖读投票取多数碱基（平票取小 nibble，确定性），
/// 重叠位点只存一次；参考段存合并后的连续 run。first-wins 单读样本会被测序错误
/// 污染（查询读相对它的失配 ≈ 2× 错误率）；多数票洗掉错误 → 参考 ≈ 真实参考
/// （rep.bam 探针：DELTA 失配 525,018 → 127,530，失配读 122,012 → 41,569）。
/// 长度不入 blob——解码端从 CIGAR 推（cigar_qlen == seq 长，编码端校验、否则回退 LIT）：
///   SR_LIT   [0]                                seq 入扁平流（unmapped / qlen≠seq长 / 参考未覆盖）
///   SR_MATCH [1]                                seq == 参考 span
///   SR_DELTA [2][varint nmis][(varint idx, base)×nmis]  等长失配表
pub fn selfref_encode(recs: &[BamRecord]) -> (Vec<u8>, Vec<Vec<u8>>, Vec<u8>) {
    use std::collections::HashMap;
    // pass 1a：逐位点投票。flag&4 读不参与：其序列与坐标无关（rep.bam 实测与参考
    // 25.2% 一致 = 随机），投票会污染参考。
    let mut nib_of = [0u8; 256];
    for (n, &c) in SEQ_TABLE.iter().enumerate() {
        nib_of[c as usize] = n as u8;
    }
    let mut votes: HashMap<(i32, i32), [u16; 16]> = HashMap::new();
    for r in recs {
        if r.flag & 0x4 != 0 || r.ref_id < 0 || r.pos < 0 {
            continue;
        }
        for (i, &b) in r.seq.iter().enumerate() {
            let n = nib_of[b as usize] as usize;
            let cnt = votes.entry((r.ref_id, r.pos + i as i32)).or_insert([0u16; 16]);
            cnt[n] = cnt[n].saturating_add(1);
        }
    }
    // pass 1b：共识提取（多数碱基；平票取小 nibble——确定性即可，无损由 DELTA 保证）
    let mut painted: HashMap<(i32, i32), u8> = HashMap::with_capacity(votes.len());
    for (&k, counts) in &votes {
        let mut best = 0usize;
        for n in 1..16 {
            if counts[n] > counts[best] {
                best = n;
            }
        }
        painted.insert(k, SEQ_TABLE[best]);
    }
    drop(votes);
    // 参考图 → 连续 run（按 (ref_id,pos) 排序 + 合并相邻位点）
    let mut pts: Vec<((i32, i32), u8)> = painted.iter().map(|(&k, &v)| (k, v)).collect();
    pts.sort_unstable_by_key(|x| x.0);
    let mut runs: Vec<(i32, i32, Vec<u8>)> = Vec::new();
    for &((rid, p), b) in &pts {
        match runs.last_mut() {
            Some(last) if last.0 == rid && last.1 + last.2.len() as i32 == p => last.2.push(b),
            _ => runs.push((rid, p, vec![b])),
        }
    }
    // 参考段：varint(n) + n×[varint ref_id, varint start, varint len] + 拼接 seq
    let mut ref_sec = Vec::new();
    crate::varint::write_varint(&mut ref_sec, runs.len() as u64);
    for run in &runs {
        crate::varint::write_varint(&mut ref_sec, run.0 as u64);
        crate::varint::write_varint(&mut ref_sec, run.1 as u64);
        crate::varint::write_varint(&mut ref_sec, run.2.len() as u64);
    }
    for run in &runs {
        ref_sec.extend_from_slice(&run.2);
    }
    // pass 2：逐读对照参考图编码
    let mut blobs: Vec<Vec<u8>> = Vec::with_capacity(recs.len());
    let mut flat: Vec<&[u8]> = Vec::new();
    for r in recs {
        let mapped = r.flag & 0x4 == 0 && r.ref_id >= 0 && r.pos >= 0;
        // 长度须能由 CIGAR 在解码端推出（qlen == seq 长），否则回退 LIT（畸形读兜底）
        if !mapped || cigar_qlen(r.cigar.iter().copied()) != r.seq.len() {
            blobs.push(vec![SR_LIT]);
            flat.push(r.seq.as_slice());
            continue;
        }
        let len = r.seq.len();
        let mut refspan = Vec::with_capacity(len);
        let mut covered = true;
        for i in 0..len {
            match painted.get(&(r.ref_id, r.pos + i as i32)) {
                Some(&b) => refspan.push(b),
                None => {
                    covered = false;
                    break;
                }
            }
        }
        if !covered {
            blobs.push(vec![SR_LIT]);
            flat.push(r.seq.as_slice());
            continue;
        }
        if refspan == r.seq {
            blobs.push(vec![SR_MATCH]);
        } else {
            let mut b = vec![SR_DELTA];
            let mm: Vec<(usize, u8)> = r
                .seq
                .iter()
                .enumerate()
                .filter(|(i, &b)| refspan[*i] != b)
                .map(|(i, &b)| (i, b))
                .collect();
            crate::varint::write_varint(&mut b, mm.len() as u64);
            for (i, base) in mm {
                crate::varint::write_varint(&mut b, i as u64);
                b.push(base);
            }
            blobs.push(b);
        }
    }
    (ref_sec, blobs, pack_seq_4bit(&flat))
}

/// [`selfref_encode`] 的逆：参考段（runs）+ per-record blob + 扁平流（4bit）
/// + (flag, ref_id, pos) 列 → seq。解码端从参考段重建参考图（位置 → 碱基）。
pub fn selfref_decode(
    tmpl: &[u8],
    blobs: &[Vec<u8>],
    flat_packed: &[u8],
    flag: &[u8],
    refid: &[i32],
    pos: &[i32],
    qlens: &[usize],
) -> GzResult<Vec<Vec<u8>>> {
    use std::collections::HashMap;
    // 解析参考段：varint(n) + n×[varint ref_id, varint start, varint len] + 拼接 seq
    let mut p = 0usize;
    let n_runs = crate::varint::read_varint(tmpl, &mut p)? as usize;
    let mut coords: Vec<(i32, i32, usize)> = Vec::with_capacity(n_runs.min(1 << 20));
    for _ in 0..n_runs {
        let rid = crate::varint::read_varint(tmpl, &mut p)? as i32;
        let start = crate::varint::read_varint(tmpl, &mut p)? as i32;
        let len = crate::varint::read_varint(tmpl, &mut p)? as usize;
        coords.push((rid, start, len));
    }
    let mut painted: HashMap<(i32, i32), u8> = HashMap::with_capacity(tmpl.len().min(1 << 22));
    for &(rid, start, len) in &coords {
        if p + len > tmpl.len() {
            return Err(GzError::Binary("selfref: 参考段越界".into()));
        }
        for i in 0..len {
            painted.insert((rid, start + i as i32), tmpl[p + i]);
        }
        p += len;
    }
    let flat = unpack_seq_4bit(flat_packed)?;
    let n = flag.len() / 2;
    let mut flat_i = 0usize;
    let mut out = Vec::with_capacity(n);
    for i in 0..n {
        let fl = u16::from_le_bytes(flag[i * 2..i * 2 + 2].try_into().unwrap());
        let blob = blobs.get(i).ok_or_else(|| GzError::Binary("selfref: blob 缺失".into()))?;
        let mut bp = 0usize;
        let mode = *blob.first().ok_or_else(|| GzError::Binary("selfref: blob 空".into()))?;
        bp += 1;
        let seq = match mode {
            SR_LIT => {
                let s = flat
                    .get(flat_i)
                    .ok_or_else(|| GzError::Binary("selfref: 扁平流越界".into()))?;
                flat_i += 1;
                s.clone()
            }
            SR_MATCH | SR_DELTA => {
                let (rid, pos_i) = (refid[i], pos[i]);
                if fl & 0x4 != 0 || rid < 0 || pos_i < 0 {
                    return Err(GzError::Binary("selfref: unmapped 却非 LIT".into()));
                }
                let len = qlens[i];
                let mut s = Vec::with_capacity(len);
                for k in 0..len {
                    match painted.get(&(rid, pos_i + k as i32)) {
                        Some(&b) => s.push(b),
                        None => return Err(GzError::Binary("selfref: 参考 span 越界".into())),
                    }
                }
                if mode == SR_DELTA {
                    let nmis = crate::varint::read_varint(blob, &mut bp)? as usize;
                    for _ in 0..nmis {
                        let idx = crate::varint::read_varint(blob, &mut bp)? as usize;
                        let base = *blob
                            .get(bp)
                            .ok_or_else(|| GzError::Binary("selfref: 失配碱基越界".into()))?;
                        bp += 1;
                        if idx >= s.len() {
                            return Err(GzError::Binary("selfref: 失配索引越界".into()));
                        }
                        s[idx] = base;
                    }
                }
                s
            }
            other => return Err(GzError::Binary(format!("selfref: 未知 mode {other}"))),
        };
        out.push(seq);
    }
    if flat_i != flat.len() {
        return Err(GzError::Binary(format!(
            "selfref: 扁平流未耗尽（余 {} 条）",
            flat.len() - flat_i
        )));
    }
    Ok(out)
}

#[cfg(test)]
mod selfref_tests {
    use super::*;

    fn rec(flag: u16, ref_id: i32, pos: i32, seq: &[u8]) -> BamRecord {
        // 单 M op（长度 = seq 长）→ cigar_qlen == seq.len()（解码端从 CIGAR 推长度）
        let cigar = if seq.is_empty() { vec![] } else { vec![(seq.len() as u32) << 4] };
        BamRecord {
            read_name: vec![],
            flag,
            ref_id,
            pos,
            mapq: 0,
            bin: 0,
            next_ref_id: -1,
            next_pos: -1,
            tlen: 0,
            cigar,
            seq: seq.to_vec(),
            seq_pad: 0,
            qual: vec![],
            tags: vec![],
        }
    }

    #[test]
    fn selfref_roundtrip() {
        let recs = vec![
            rec(0, 0, 100, b"ACGTACGT"), // (0,100) 首读→模板
            rec(0, 0, 100, b"ACGTACGT"), // 精确重复→MATCH
            rec(0, 0, 100, b"ACGAACGT"), // 1 失配→DELTA
            rec(4, -1, 0, b"TTTT"),      // unmapped→扁平流
            rec(0, 1, 50, b"GGCC"),      // (1,50) 首读→模板
            rec(0, 1, 50, b"GGTT"),      // 失配→DELTA
            rec(0, 1, 50, b"GG"),        // 参考 span 前缀（[50,52)="GG"）→MATCH
            rec(0, 0, 200, b"AAAA"),     // (0,200) 首读→涂参考
            rec(0, 2, 10, b""),          // 空序列 mapped→MATCH（空 span，不涂参考）
            rec(0, 2, 10, b"AC"),        // 首读自涂参考 span→MATCH（mapped 读恒被自身覆盖）
            rec(0, 0, 100, b"ACGTACGT"), // 再重复→MATCH
        ];
        let (tmpl, blobs, flat) = selfref_encode(&recs);
        let flag: Vec<u8> = recs.iter().flat_map(|r| r.flag.to_le_bytes()).collect();
        let refid: Vec<i32> = recs.iter().map(|r| r.ref_id).collect();
        let pos: Vec<i32> = recs.iter().map(|r| r.pos).collect();
        let qlens: Vec<usize> = recs.iter().map(|r| cigar_qlen(r.cigar.iter().copied())).collect();
        let out =
            selfref_decode(&tmpl, &blobs, &flat, &flag, &refid, &pos, &qlens).expect("decode");
        for (i, r) in recs.iter().enumerate() {
            assert_eq!(out[i], r.seq, "rec {i} 不一致");
        }
        let fl = unpack_seq_4bit(&flat).expect("flat");
        assert_eq!(fl.len(), 1, "扁平流仅 unmapped（mapped 读恒自涂参考 span，不落 LIT）");
        let nm = blobs.iter().filter(|b| b[0] == SR_MATCH).count();
        let nd = blobs.iter().filter(|b| b[0] == SR_DELTA).count();
        let nl = blobs.iter().filter(|b| b[0] == SR_LIT).count();
        assert_eq!((nm, nd, nl), (8, 2, 1), "MATCH/DELTA/LIT 计数");
    }

    #[test]
    fn selfref_consensus_majority_wins() {
        // 重叠读分歧：pos0 两读 A、一读 C → 共识参考取 A（多数），first-wins 会取首读的 C。
        // C 读 → DELTA（相对共识参考），A 读 → MATCH；round-trip 无损。
        let recs = vec![
            rec(0, 0, 0, b"CCGT"), // 首读（旧参考语义下会涂 C）
            rec(0, 0, 0, b"ACGT"),
            rec(0, 0, 0, b"ACGT"), // pos0 多数 = A
        ];
        let (tmpl, blobs, flat) = selfref_encode(&recs);
        assert_eq!(blobs[0][0], SR_DELTA, "C 读应失配于共识参考 A");
        assert_eq!(blobs[1], vec![SR_MATCH], "A 读 == 共识参考");
        assert_eq!(blobs[2], vec![SR_MATCH]);
        let flag: Vec<u8> = recs.iter().flat_map(|r| r.flag.to_le_bytes()).collect();
        let refid: Vec<i32> = recs.iter().map(|r| r.ref_id).collect();
        let pos: Vec<i32> = recs.iter().map(|r| r.pos).collect();
        let qlens: Vec<usize> = recs.iter().map(|r| cigar_qlen(r.cigar.iter().copied())).collect();
        let out = selfref_decode(&tmpl, &blobs, &flat, &flag, &refid, &pos, &qlens).expect("decode");
        assert_eq!(out[0], b"CCGT");
        assert_eq!(out[1], b"ACGT");
        assert_eq!(out[2], b"ACGT");
    }

    #[test]
    fn selfref_all_unmapped() {
        // 无 mapped 读的 VBlock：空参考（0 run），全部走扁平流（含空序列）
        let recs = vec![rec(4, -1, -1, b"ACGT"), rec(4, -1, -1, b"")];
        let (tmpl, blobs, flat) = selfref_encode(&recs);
        assert_eq!(tmpl, [0u8], "空参考 = varint(0)");
        let flag: Vec<u8> = recs.iter().flat_map(|r| r.flag.to_le_bytes()).collect();
        let refid: Vec<i32> = recs.iter().map(|r| r.ref_id).collect();
        let pos: Vec<i32> = recs.iter().map(|r| r.pos).collect();
        let qlens: Vec<usize> = recs.iter().map(|r| cigar_qlen(r.cigar.iter().copied())).collect();
        let out =
            selfref_decode(&tmpl, &blobs, &flat, &flag, &refid, &pos, &qlens).expect("decode");
        for (i, r) in recs.iter().enumerate() {
            assert_eq!(out[i], r.seq, "rec {i} 不一致");
        }
    }
}

/// 参考感知的 BAM 编解码器（ART 式 SEQ 差分）。
pub struct BamWithRef {
    reference: std::sync::Arc<Reference>,
}
impl BamWithRef {
    pub fn new(reference: std::sync::Arc<Reference>) -> Self {
        BamWithRef { reference }
    }
}

impl FormatCodec for BamWithRef {
    fn format_id(&self) -> u8 {
        FORMAT_BAM
    }
    fn name(&self) -> &'static str {
        "BAM(ART)"
    }
    fn scan_vblock(&self, buf: &[u8], max_bytes: usize, final_chunk: bool) -> GzResult<VblockSpan> {
        bam_scan(buf, max_bytes, final_chunk)
    }
    fn to_sections(&self, raw: &[u8]) -> GzResult<Vec<SectionData>> {
        // 单次解析融合版：列式转置 + ART 差分 blob 同一记录循环完成
        //（旧实现双份解析记录 + 逐记录物化期望向量——BAM 压缩耗时主因）。
        bam_sections(raw, Some(&self.reference), false)
    }
    fn from_sections(&self, sections: &[SectionData]) -> GzResult<Vec<u8>> {
        let get = |kind: u8| -> &[u8] {
            sections.iter().find(|s| s.kind == kind).map(|s| s.data.as_slice()).unwrap_or(&[])
        };
        let mut out = Vec::new();
        if let Some(h) = sections.iter().find(|s| s.kind == bam_section::HEADER) {
            out.extend_from_slice(&h.data);
        }
        let rn = decode_read_names(sections)?;
        let n = rn.len();
        let cig = unpack_columns(get(bam_section::CIGAR))?;
        let seq_art = unpack_columns(get(bam_section::SEQ))?;
        let qual = unpack_columns(get(bam_section::QUAL))?;
        let tags = decode_tags_columns(get(bam_section::TAGS))?;
        let flag = get(bam_section::FLAG);
        let mapq = get(bam_section::MAPQ);
        let bin = get(bam_section::BIN);
        let tlen = get(bam_section::TLEN);
        let refid = unpack_delta_i32(get(bam_section::REFID))?;
        let pos = unpack_delta_i32(get(bam_section::POS))?;
        let nref = unpack_delta_i32(get(bam_section::NEXT_REF))?;
        // NEXT_POS：mate offset 段（kind 68）优先；老文件只有列差分（kind 58）
        let npos = if let Some(m) = sections.iter().find(|s| s.kind == bam_section::NEXT_POS_MATE) {
            unpack_mate_offset(&m.data, &pos)?
        } else {
            unpack_delta_i32(get(bam_section::NEXT_POS))?
        };
        for i in 0..n {
            let cigar: Vec<u32> =
                cig[i].chunks_exact(4).map(|c| u32::from_le_bytes(c.try_into().unwrap())).collect();
            // 先构造不含 seq 的记录以计算期望
            let partial = BamRecord {
                read_name: rn[i].clone(),
                flag: u16::from_le_bytes(flag[i * 2..i * 2 + 2].try_into().unwrap()),
                ref_id: refid[i],
                pos: pos[i],
                mapq: mapq[i],
                bin: u16::from_le_bytes(bin[i * 2..i * 2 + 2].try_into().unwrap()),
                next_ref_id: nref[i],
                next_pos: npos[i],
                tlen: i32::from_le_bytes(tlen[i * 4..i * 4 + 4].try_into().unwrap()),
                cigar,
                seq: Vec::new(),
                seq_pad: 0,
                qual: qual[i].clone(),
                tags: tags[i].clone(),
            };
            let (seq, pad) = decode_seq_art(&seq_art[i], &partial, &self.reference)?;
            let mut r = partial;
            r.seq = seq;
            r.seq_pad = pad;
            out.extend_from_slice(&bam_record_to_bytes(&r));
        }
        Ok(out)
    }
}

/// 并行解析 BAM：BGZF 解压后按记录边界切块，rayon 并行解码各块，按序合并（结果与串行一致）。
pub fn parse_bam_parallel(bgzf: &[u8], block_bytes: usize) -> GzResult<BamData> {
    use rayon::prelude::*;
    let raw = bgzf_decompress(bgzf)?;
    let (header, hend) = parse_bam_header(&raw)?;
    let block_bytes = block_bytes.max(1);
    let mut ranges: Vec<(usize, usize)> = Vec::new();
    let mut o = hend;
    let mut cur = hend;
    while o < raw.len() {
        if o + 4 > raw.len() {
            return Err(GzError::Binary("BAM 记录长度字段越界".into()));
        }
        let bs = u32::from_le_bytes(raw[o..o + 4].try_into().unwrap()) as usize;
        let end = o + 4 + bs;
        if end > raw.len() {
            return Err(GzError::Binary(format!("BAM block_size 越界: {bs}")));
        }
        o = end;
        if o - cur >= block_bytes {
            ranges.push((cur, o));
            cur = o;
        }
    }
    if cur < raw.len() {
        ranges.push((cur, raw.len()));
    }
    let parts: Vec<GzResult<Vec<BamRecord>>> = ranges
        .par_iter()
        .map(|(s, e)| {
            let mut o = *s;
            let mut recs = Vec::new();
            while o < *e {
                recs.push(parse_one_record(&raw, &mut o)?);
            }
            Ok(recs)
        })
        .collect();
    let mut records = Vec::new();
    for p in parts {
        records.extend(p?);
    }
    Ok(BamData { header, records })
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn bgzf_roundtrip() {
        let data = b"hello bam hello bam".repeat(1000);
        let z = bgzf_compress(&data).unwrap();
        let back = bgzf_decompress(&z).unwrap();
        assert_eq!(back, data);
    }

    #[test]
    fn mate_offset_roundtrip() {
        // 边界：npos=−1（mate 未定位）、pos=−1、i32 极值（i64 差不溢出）
        let pos = vec![0, 100, -1, i32::MAX - 1, 5_000, -100];
        let npos = vec![300, -1, 999, 0, i32::MIN, 7];
        let packed = pack_mate_offset(&pos, &npos);
        assert_eq!(unpack_mate_offset(&packed, &pos).unwrap(), npos);
        // 空列
        let packed0 = pack_mate_offset(&[], &[]);
        assert_eq!(unpack_mate_offset(&packed0, &[]).unwrap(), Vec::<i32>::new());
        // 计数越界 → 报错不 panic
        let mut bad = Vec::new();
        crate::varint::write_varint(&mut bad, 99);
        crate::varint::write_zigzag(&mut bad, 1);
        assert!(unpack_mate_offset(&bad, &pos).is_err());
    }

    /// 测试助手：拼一个 aux tag blob（2B 名 + 1B 类型 + 值）
    fn aux(name: &[u8; 2], tc: u8, val: &[u8]) -> Vec<u8> {
        let mut v = Vec::with_capacity(3 + val.len());
        v.extend_from_slice(name);
        v.push(tc);
        v.extend_from_slice(val);
        v
    }

    #[test]
    fn tags_split_roundtrip_mixed() {
        // 定长（YT:Z 定长串、NM:i 4B）+ 变长（MD:Z）+ 部分记录缺 tag + 空记录
        let r0 = [aux(b"YT", b'Z', b"abc\0"), aux(b"MD", b'Z', b"3A\0")].concat();
        let r1 = aux(b"YT", b'Z', b"xy\0");
        let r2 = [aux(b"MD", b'Z', b"10C\0"), aux(b"NM", b'i', &5i32.to_le_bytes())].concat();
        let blobs: Vec<Vec<u8>> = vec![r0, r1, r2, Vec::new()];
        let refs: Vec<&[u8]> = blobs.iter().map(|b| b.as_slice()).collect();
        let enc = encode_tags_columns(&refs);
        assert_eq!(enc[0], TAGS_SPLIT_MAGIC, "应走分列布局");
        assert_eq!(decode_tags_columns(&enc).unwrap(), blobs);
    }

    #[test]
    fn tags_split_dict_column_roundtrip() {
        // 变长列唯一值 << 记录数 → 应选字典变体（kind=2）且 round-trip 无损。
        // 3 个唯一值（长度互异 → 变长列）× 2,000 条：变长 raw ≈ 12.7K，字典 raw ≈ 2K——
        // 编码尺寸 < 5K 即证明走了字典路径。
        let uniq: Vec<Vec<u8>> =
            vec![b"90\0".to_vec(), b"23T4\0".to_vec(), b"2T0T23ABCDEF\0".to_vec()];
        let mut blobs: Vec<Vec<u8>> = Vec::new();
        for r in 0..2000 {
            let mut b = Vec::new();
            b.extend_from_slice(b"MD");
            b.push(b'Z');
            b.extend_from_slice(&uniq[r % 3]);
            blobs.push(b);
        }
        let refs: Vec<&[u8]> = blobs.iter().map(|b| b.as_slice()).collect();
        let enc = encode_tags_columns(&refs);
        assert_eq!(enc[0], TAGS_SPLIT_MAGIC, "应走分列布局");
        assert!(enc.len() < 5_000, "应选字典列（enc {} 字节）", enc.len());
        assert_eq!(decode_tags_columns(&enc).unwrap(), blobs);
        // 唯一值多时字典不划算（全唯一 → 字典 raw 恒大于变长）→ 回退变长列，仍无损
        let mut blobs2: Vec<Vec<u8>> = Vec::new();
        for r in 0..200 {
            let mut b = Vec::new();
            b.extend_from_slice(b"MD");
            b.push(b'Z');
            b.extend_from_slice(format!("unique-value-{}\0", r).as_bytes());
            blobs2.push(b);
        }
        let refs2: Vec<&[u8]> = blobs2.iter().map(|b| b.as_slice()).collect();
        let enc2 = encode_tags_columns(&refs2);
        assert_eq!(decode_tags_columns(&enc2).unwrap(), blobs2);
    }

    #[test]
    fn tags_split_delta_column_roundtrip() {
        // 近重复定长 1B 列（AA/BB 相同）：BB 应走差值列（base=AA，zstd 验证 delta 更小）且无损
        let mut seed = 0x9E37_79B9_7F4A_7C15u64;
        let mut blobs: Vec<Vec<u8>> = Vec::new();
        for _r in 0..3000 {
            seed = seed
                .wrapping_mul(6364136223846793005)
                .wrapping_add(1442695040888963407);
            let a = (seed >> 33) as u8;
            let mut b = Vec::new();
            b.extend_from_slice(b"AA");
            b.push(b'C');
            b.push(a);
            b.extend_from_slice(b"BB");
            b.push(b'C');
            b.push(a); // BB == AA
            blobs.push(b);
        }
        let refs: Vec<&[u8]> = blobs.iter().map(|b| b.as_slice()).collect();
        let enc = encode_tags_columns(&refs);
        assert_eq!(enc[0], TAGS_SPLIT_MAGIC);
        assert_eq!(decode_tags_columns(&enc).unwrap(), blobs);
        // 对照：相异列（差值不比直存小 → 不走 delta），仍无损
        let mut seed2 = 0x1234_5678_ABCD_EF01u64;
        let mut blobs2: Vec<Vec<u8>> = Vec::new();
        for _r in 0..3000 {
            seed2 = seed2
                .wrapping_mul(6364136223846793005)
                .wrapping_add(1442695040888963407);
            let a = (seed2 >> 33) as u8;
            seed2 = seed2
                .wrapping_mul(6364136223846793005)
                .wrapping_add(1442695040888963407);
            let b = (seed2 >> 33) as u8;
            let mut blob = Vec::new();
            blob.extend_from_slice(b"AA");
            blob.push(b'C');
            blob.push(a);
            blob.extend_from_slice(b"BB");
            blob.push(b'C');
            blob.push(b);
            blobs2.push(blob);
        }
        let refs2: Vec<&[u8]> = blobs2.iter().map(|b| b.as_slice()).collect();
        let enc2 = encode_tags_columns(&refs2);
        assert_eq!(decode_tags_columns(&enc2).unwrap(), blobs2);
    }

    #[test]
    fn tags_split_fallback_on_bad_type() {
        // 未知类型字符 → 回退
        let blob = vec![b'X', b'X', b'Q', 1, 2, 3];
        let refs: Vec<&[u8]> = vec![&blob];
        let enc = encode_tags_columns(&refs);
        assert_ne!(enc[0], TAGS_SPLIT_MAGIC);
        assert_eq!(decode_tags_columns(&enc).unwrap(), vec![blob]);
    }

    #[test]
    fn tags_split_mixed_order_via_patterns() {
        // 记录内 tag 顺序不一致：模式表应吸收差异，仍走分列布局且无损
        let a = [aux(b"YT", b'Z', b"a\0"), aux(b"MD", b'Z', b"b\0")].concat();
        let b = [aux(b"MD", b'Z', b"c\0"), aux(b"YT", b'Z', b"d\0")].concat();
        let refs: Vec<&[u8]> = vec![&a, &b];
        let enc = encode_tags_columns(&refs);
        assert_eq!(enc[0], TAGS_SPLIT_MAGIC, "模式表应吸收乱序，不应回退");
        assert_eq!(decode_tags_columns(&enc).unwrap(), vec![a, b]);
    }

    #[test]
    fn tags_split_duplicate_type_in_record() {
        // 同记录重复类型：模式表可表达（序列含重复类型），无损
        let blob = [aux(b"NM", b'C', b"\x01"), aux(b"NM", b'C', b"\x02")].concat();
        let refs: Vec<&[u8]> = vec![&blob];
        let enc = encode_tags_columns(&refs);
        assert_eq!(enc[0], TAGS_SPLIT_MAGIC);
        assert_eq!(decode_tags_columns(&enc).unwrap(), vec![blob]);
    }

    #[test]
    fn tags_split_fallback_when_no_tags() {
        // 有记录但全空 tag（k==0）：回退旧布局（更小，且照常可解）
        let blobs: Vec<Vec<u8>> = vec![Vec::new(), Vec::new()];
        let refs: Vec<&[u8]> = blobs.iter().map(|b| b.as_slice()).collect();
        let enc = encode_tags_columns(&refs);
        assert_ne!(enc[0], TAGS_SPLIT_MAGIC);
        assert_eq!(decode_tags_columns(&enc).unwrap(), blobs);
    }

    #[test]
    fn tags_split_mixed_lengths_trailing_run() {
        // 回归：混合长度列且末段重复（值长 [3,4,4]）——旧收敛式判定会把状态
        // 重置回 Some(4)，误判为定长；真实数据（rep.bam）实测触发过解码越界。
        let r0 = aux(b"MD", b'Z', b"aa\0");
        let r1 = aux(b"MD", b'Z', b"bbb\0");
        let r2 = aux(b"MD", b'Z', b"ccc\0");
        let r3 = aux(b"MD", b'Z', b"ddd\0");
        let blobs: Vec<Vec<u8>> = vec![r0, r1, r2, r3];
        let refs: Vec<&[u8]> = blobs.iter().map(|b| b.as_slice()).collect();
        let enc = encode_tags_columns(&refs);
        assert_eq!(enc[0], TAGS_SPLIT_MAGIC);
        assert_eq!(decode_tags_columns(&enc).unwrap(), blobs);
    }

    #[test]
    fn tags_split_legacy_compat() {
        // 无 0xFF 标志（旧文件 pack_columns 格式）照常解
        let blob = aux(b"AS", b'i', &7i32.to_le_bytes());
        let enc = pack_columns(&[blob.as_slice()]);
        assert_ne!(enc[0], TAGS_SPLIT_MAGIC);
        assert_eq!(decode_tags_columns(&enc).unwrap(), vec![blob]);
    }

    #[test]
    fn tags_split_b_array_roundtrip() {
        // B 型数组：subtype + count + 元素
        let mut val = vec![b'C'];
        val.extend_from_slice(&3u32.to_le_bytes());
        val.extend_from_slice(&[1, 2, 3]);
        let blob = aux(b"ZZ", b'B', &val);
        let refs: Vec<&[u8]> = vec![&blob];
        let enc = encode_tags_columns(&refs);
        assert_eq!(enc[0], TAGS_SPLIT_MAGIC);
        assert_eq!(decode_tags_columns(&enc).unwrap(), vec![blob]);
    }

    /// R7：`bgzf_members` 的 64KiB 分块改为 rayon 并行后，必须与「逐块串行」
    /// 产出逐字节相同（成员边界、CRC/ISIZE 全部不变）。
    #[test]
    fn bgzf_members_parallel_equals_serial_chunking() {
        let mut raw: Vec<u8> = Vec::new();
        let mut x = 0x2545_F491_4F6C_DD1Du64;
        while raw.len() < 200_000 {
            x = x.wrapping_mul(636_413_622_384_679_3005).wrapping_add(1442695040888963407);
            raw.extend_from_slice(&x.to_le_bytes());
            raw.extend_from_slice(b"ACGTN");
        }
        // 串行参照实现（与并行版同一 deflate_block，只是不用 rayon）
        let mut serial: Vec<u8> = Vec::new();
        for chunk in raw.chunks(0x1_0000) {
            serial.extend_from_slice(&deflate_block(chunk).unwrap());
        }
        assert_eq!(bgzf_members(&raw).unwrap(), serial, "并行分块 BGZF 应与串行逐字节一致");
        // 且解压回原文
        let back = bgzf_decompress(&bgzf_compress(&raw).unwrap()).unwrap();
        assert_eq!(back, raw);
    }

    #[test]
    fn bgzf_streaming_reader_matches() {
        let data = b"ACGT".repeat(50000);
        let z = bgzf_compress(&data).unwrap();
        let mut rd = BgzfReader::new(&z[..]);
        let mut out = Vec::new();
        rd.read_to_end(&mut out).unwrap();
        assert_eq!(out, data);
    }

    #[test]
    fn bgzf_detects_corruption() {
        let data = b"abcdefgh".repeat(100);
        let mut z = bgzf_compress(&data).unwrap();
        let mid = z.len() / 2;
        z[mid] ^= 0xFF;
        assert!(bgzf_decompress(&z).is_err());
    }

    #[test]
    fn bam_scan_block_full_returns_span() {
        // 合成 BAM：100 条 × ~160B ≈ 16KB，max_bytes=4KB → 必触发块满路径。
        // 历史 bug：块满 break 落入 need-more 分支返回 bytes:0 → 调用方永不消费缓冲、死循环。
        let recs: Vec<BamRecord> = (0..100)
            .map(|i| BamRecord {
                read_name: format!("r{i}\0").into_bytes(),
                flag: 0,
                ref_id: 0,
                pos: i * 10,
                mapq: 60,
                bin: 4681,
                next_ref_id: -1,
                next_pos: -1,
                tlen: 0,
                cigar: vec![100 << 4],
                seq: vec![b'A'; 100],
                seq_pad: 0,
                qual: vec![30; 100],
                tags: Vec::new(),
            })
            .collect();
        let d = BamData {
            header: BamHeader {
                text: "@HD\tVN:1.6\n@SQ\tSN:chr1\tLN:100000\n".to_string(),
                refs: vec![("chr1".to_string(), 100000)],
            },
            records: recs,
        };
        let raw = bam_to_raw(&d);
        assert!(raw.len() > 8192, "测试数据应超过两个块: {}", raw.len());
        // 非末尾 + 块满 → 必须返回非零 span
        let span = bam_scan(&raw, 4096, false).unwrap();
        assert!(span.bytes > 0 && span.bytes <= 4096 + 256, "块满必须返回 span，实际 {span:?}");
        assert!(span.records > 0);
        // final_chunk 不绕过 max_bytes：块满仍一块一收尾（剩余由调用方下一轮消费）
        let span2 = bam_scan(&raw, 4096, true).unwrap();
        assert!(
            span2.bytes > 0 && span2.bytes <= 4096 + 256,
            "final_chunk 块满也应返回一块 span，实际 {span2:?}"
        );
        // max_bytes 足够大 + 末尾 → 全部消费
        let span3 = bam_scan(&raw, 1 << 20, true).unwrap();
        assert_eq!(span3.bytes, raw.len());
        assert_eq!(span3.records, 100);
    }

    #[test]
    fn bam_container_multivblock_roundtrip() {
        // >64KB 合成 BAM + 小 VBlock → 走流式扫描的块满路径，端到端字节级一致。
        let bgzf = crate::synth::synth_bam(5_000, 60, 13);
        let raw = bgzf_decompress(&bgzf).unwrap();
        assert!(raw.len() > 65536, "测试数据应超过一个读取块: {}", raw.len());
        let opts = crate::container::CompressOptions {
            vblock_bytes: 4096,
            threads: 2,
            ..crate::container::CompressOptions::default()
        };
        let c = crate::container::compress(&raw, &Bam, &opts).unwrap();
        let back = crate::container::decompress(&c).unwrap();
        assert_eq!(back, raw);
    }

    #[test]
    fn bam_raw_roundtrip() {
        let d = BamData {
            header: BamHeader {
                text: "@HD\tVN:1.6\n@SQ\tSN:chr1\tLN:1000\n".to_string(),
                refs: vec![("chr1".to_string(), 1000)],
            },
            records: vec![BamRecord {
                read_name: b"r1\0\0".to_vec(),
                flag: 0,
                ref_id: 0,
                pos: 99,
                mapq: 60,
                bin: 4681,
                next_ref_id: -1,
                next_pos: -1,
                tlen: 0,
                cigar: vec![(5 << 4)],
                seq: b"ACGTA".to_vec(),
                seq_pad: 0,
                qual: vec![40, 40, 40, 40, 40],
                tags: b"NMC\0".to_vec(),
            }],
        };
        let raw = bam_to_raw(&d);
        let back = parse_bam_raw(&raw).unwrap();
        assert_eq!(back.records[0].qname(), "r1");
        assert_eq!(back.records[0].seq, b"ACGTA");
        assert_eq!(back.records[0].pos, 99);
        assert_eq!(back.records[0].cigar, vec![5 << 4]);
    }

    #[test]
    fn bam_container_roundtrip() {
        let d = BamData {
            header: BamHeader {
                text: "@HD\tVN:1.6\n".to_string(),
                refs: vec![("chr1".to_string(), 1000)],
            },
            records: vec![
                BamRecord {
                    read_name: b"a\0".to_vec(),
                    flag: 99,
                    ref_id: 0,
                    pos: 10,
                    mapq: 60,
                    bin: 4681,
                    next_ref_id: 0,
                    next_pos: 20,
                    tlen: 105,
                    cigar: vec![(5 << 4)],
                    seq: b"ACGTA".to_vec(),
                    seq_pad: 0,
                    qual: vec![30, 30, 30, 30, 30],
                    tags: Vec::new(),
                },
                BamRecord {
                    read_name: b"bb\0".to_vec(),
                    flag: 0,
                    ref_id: 0,
                    pos: 50,
                    mapq: 1,
                    bin: 4682,
                    next_ref_id: -1,
                    next_pos: -1,
                    tlen: 0,
                    cigar: vec![],
                    seq: b"TT".to_vec(),
                    seq_pad: 0,
                    qual: vec![2, 2],
                    tags: b"NMH00".to_vec(),
                },
            ],
        };
        let raw = bam_to_raw(&d);
        let secs = Bam.to_sections(&raw).unwrap();
        let back = Bam.from_sections(&secs).unwrap();
        assert_eq!(back, raw);
    }
}
