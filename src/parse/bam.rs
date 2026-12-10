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
use flate2::write::DeflateEncoder;
use flate2::Compression;
use std::io::{Read, Write};

const SEQ_TABLE: &[u8; 16] = b"=ACMGRSVTWYHKDBN";
const CIGAR_OPS: &[u8] = b"MIDNSHP=X";
const BGZF_EOF: &[u8] = &[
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

/// 把原始字节压缩为 BGZF（按 64 KiB 分块 + EOF）。
pub fn bgzf_compress(raw: &[u8]) -> GzResult<Vec<u8>> {
    const MAX_UNC: usize = 0x1_0000;
    let mut out = Vec::new();
    if raw.is_empty() {
        out.extend_from_slice(&deflate_block(&[])?);
    }
    let mut i = 0usize;
    while i < raw.len() {
        let end = (i + MAX_UNC).min(raw.len());
        out.extend_from_slice(&deflate_block(&raw[i..end])?);
        i = end;
    }
    out.extend_from_slice(BGZF_EOF);
    Ok(out)
}

fn deflate_block(uncomp: &[u8]) -> GzResult<Vec<u8>> {
    let mut enc = DeflateEncoder::new(Vec::new(), Compression::new(6));
    enc.write_all(uncomp)?;
    let deflated = enc.finish()?;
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
    pub const SEQ_PACKED: u8 = 65;
    /// READ_NAME 段：变宽 token 模板编码。与旧 READ_NAME 段（pack_columns）并存——
    /// `from_sections` 按存在与否分派，老文件照常解。结构化读名（SRR `<run>.<序号>` 序号
    /// 位宽可变）由此吃上列式红利；不成形的读名回退 pack_columns。
    pub const READ_NAME_TMPL: u8 = 66;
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
        bam_sections(raw, None)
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
        // SEQ：优先新 SEQ_PACKED（4-bit 打包）；旧文件（ASCII SEQ 段）回退旧段
        let seq = if let Some(sp) = sections.iter().find(|s| s.kind == bam_section::SEQ_PACKED) {
            unpack_seq_4bit(&sp.data)?
        } else {
            unpack_columns(get(bam_section::SEQ))?
        };
        let qual = unpack_columns(get(bam_section::QUAL))?;
        let tags = unpack_columns(get(bam_section::TAGS))?;
        let flag = get(bam_section::FLAG);
        let mapq = get(bam_section::MAPQ);
        let bin = get(bam_section::BIN);
        let tlen = get(bam_section::TLEN);
        let pad = get(bam_section::SEQ_PAD);
        let refid = unpack_delta_i32(get(bam_section::REFID))?;
        let pos = unpack_delta_i32(get(bam_section::POS))?;
        let nref = unpack_delta_i32(get(bam_section::NEXT_REF))?;
        let npos = unpack_delta_i32(get(bam_section::NEXT_POS))?;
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
fn bam_sections(raw: &[u8], reference: Option<&Reference>) -> GzResult<Vec<SectionData>> {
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
        if art.is_none() {
            seq.push(&r.seq);
        }
        qual.push(&r.qual);
        tags.push(&r.tags);
        pad.push(r.seq_pad & 0xf);
    }
    let cig_refs: Vec<&[u8]> = cig.iter().map(|v| v.as_slice()).collect();
    // SEQ 段：ART 模式存差分 blob（SEQ 段）；no-ref 用 4-bit 打包（SEQ_PACKED 段，新格式）
    let (seq_kind, seq_data) = match art.as_ref() {
        Some(blobs) => {
            let blob_refs: Vec<&[u8]> = blobs.iter().map(|v| v.as_slice()).collect();
            (bam_section::SEQ, pack_columns(&blob_refs))
        }
        None => (bam_section::SEQ_PACKED, pack_seq_4bit(&seq)),
    };
    secs.push(SectionData { kind: bam_section::FLAG, data: flag });
    secs.push(SectionData { kind: bam_section::REFID, data: pack_delta_i32(&refid_v) });
    secs.push(SectionData { kind: bam_section::POS, data: pack_delta_i32(&pos_v) });
    secs.push(SectionData { kind: bam_section::MAPQ, data: mapq });
    secs.push(SectionData { kind: bam_section::BIN, data: bin });
    secs.push(SectionData { kind: bam_section::NEXT_REF, data: pack_delta_i32(&nref_v) });
    secs.push(SectionData { kind: bam_section::NEXT_POS, data: pack_delta_i32(&npos_v) });
    secs.push(SectionData { kind: bam_section::TLEN, data: tlen });
    let (rn_kind, rn_data) = encode_read_names(&rn);
    secs.push(SectionData { kind: rn_kind, data: rn_data });
    secs.push(SectionData { kind: bam_section::CIGAR, data: pack_columns(&cig_refs) });
    secs.push(SectionData { kind: seq_kind, data: seq_data });
    secs.push(SectionData { kind: bam_section::QUAL, data: pack_columns(&qual) });
    secs.push(SectionData { kind: bam_section::TAGS, data: pack_columns(&tags) });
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
        bam_sections(raw, Some(&self.reference))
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
        let tags = unpack_columns(get(bam_section::TAGS))?;
        let flag = get(bam_section::FLAG);
        let mapq = get(bam_section::MAPQ);
        let bin = get(bam_section::BIN);
        let tlen = get(bam_section::TLEN);
        let refid = unpack_delta_i32(get(bam_section::REFID))?;
        let pos = unpack_delta_i32(get(bam_section::POS))?;
        let nref = unpack_delta_i32(get(bam_section::NEXT_REF))?;
        let npos = unpack_delta_i32(get(bam_section::NEXT_POS))?;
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
        assert!(
            span.bytes > 0 && span.bytes <= 4096 + 256,
            "块满必须返回 span，实际 {span:?}"
        );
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
