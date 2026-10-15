//! 容器格式层：自研 .grz 文件布局 + **流式**压缩/解压/校验/元数据编排 + rayon 并行分块。
//!
//! 借鉴 genozip 分层（文件 → VBlock → 字段 Section → 专用 coder → 通用压缩 → 分块摘要 → Footer 索引），
//! 但字节布局**原创**，不与 genozip 兼容。压缩器按 VBlock 流式处理，峰值内存约 `threads × vblock_bytes`，
//! 不会把整个文件读入内存。
use crate::coder::Codec;
use crate::compress::{Compressor, Strategy};
use crate::error::{GzError, GzResult};
use crate::parse::{FormatCodec, SectionData};
use rayon::prelude::*;
use std::io::{Read, Seek, SeekFrom, Write};
use std::sync::Arc;
use xxhash_rust::xxh3::Xxh3;

pub const MAGIC: &[u8; 4] = b"GRNZ";
pub const VB_MAGIC: &[u8; 4] = b"VB01";
pub const FT_MAGIC: &[u8; 4] = b"GFTR";
pub const FORMAT_VERSION: u16 = 3;
pub const CODEC_VERSION: u16 = 1;

pub const FORMAT_FASTQ: u8 = 1;
pub const FORMAT_SAM: u8 = 2;
pub const FORMAT_BAM: u8 = 3;
pub const FORMAT_VCF: u8 = 4;

pub const DEFAULT_VBLOCK_BYTES: usize = 4 * 1024 * 1024;

// ------------------------- 小工具 -------------------------

fn put_u16(out: &mut Vec<u8>, v: u16) {
    out.extend_from_slice(&v.to_le_bytes());
}
fn put_u32(out: &mut Vec<u8>, v: u32) {
    out.extend_from_slice(&v.to_le_bytes());
}
fn put_u64(out: &mut Vec<u8>, v: u64) {
    out.extend_from_slice(&v.to_le_bytes());
}
fn crc32(bytes: &[u8]) -> u32 {
    let mut h = crc32fast::Hasher::new();
    h.update(bytes);
    h.finalize()
}
fn xxh3(bytes: &[u8]) -> u64 {
    xxhash_rust::xxh3::xxh3_64(bytes)
}

struct Cursor<'a> {
    buf: &'a [u8],
    pos: usize,
}
impl<'a> Cursor<'a> {
    fn new(buf: &'a [u8]) -> Self {
        Cursor { buf, pos: 0 }
    }
    fn take(&mut self, n: usize) -> GzResult<&'a [u8]> {
        if self.pos + n > self.buf.len() {
            return Err(GzError::InvalidFile("读取越界（文件被截断）".into()));
        }
        let s = &self.buf[self.pos..self.pos + n];
        self.pos += n;
        Ok(s)
    }
    fn u8(&mut self) -> GzResult<u8> {
        Ok(self.take(1)?[0])
    }
    fn u16(&mut self) -> GzResult<u16> {
        let b = self.take(2)?;
        Ok(u16::from_le_bytes([b[0], b[1]]))
    }
    fn u32(&mut self) -> GzResult<u32> {
        let b = self.take(4)?;
        Ok(u32::from_le_bytes(b.try_into().unwrap()))
    }
    fn u64(&mut self) -> GzResult<u64> {
        let b = self.take(8)?;
        Ok(u64::from_le_bytes(b.try_into().unwrap()))
    }
    fn magic(&mut self, expect: &[u8; 4]) -> GzResult<()> {
        let b = self.take(4)?;
        if b != expect {
            return Err(GzError::InvalidFile(format!("魔数不符 @ offset {}", self.pos - 4)));
        }
        Ok(())
    }
}

// ------------------------- 选项与统计 -------------------------

#[derive(Debug, Clone)]
pub struct CompressOptions {
    pub vblock_bytes: usize,
    pub strategy: Strategy,
    pub level: u32,
    pub threads: usize,
    pub checksum: bool,
    /// 参考基因组（用于 BAM/SAM 的 ART 差分编码）。
    pub reference: Option<std::sync::Arc<crate::reference::Reference>>,
    /// 是否把参考（zstd 压缩后的 FASTA）内嵌进容器；解压时无需外部 `--reference`。
    pub embed_reference: bool,
}
impl Default for CompressOptions {
    fn default() -> Self {
        CompressOptions {
            vblock_bytes: DEFAULT_VBLOCK_BYTES,
            strategy: Strategy::Auto,
            level: 6,
            threads: 0, // 0 = rayon 默认线程数
            checksum: true,
            reference: None,
            embed_reference: false,
        }
    }
}

#[derive(Debug, Clone, Default)]
pub struct Stats {
    pub original_size: u64,
    pub compressed_size: u64,
    pub record_count: u64,
    pub vblocks: u64,
    pub file_checksum: u64,
}

// ------------------------- 结构体（解析视图） -------------------------

#[derive(Debug, Clone)]
pub struct FileHeader {
    pub format_id: u8,
    pub vblock_bytes: u32,
    pub codec_version: u16,
    pub ref_present: bool,
    pub ref_digest: u64,
    pub created_by: String,
}

#[derive(Debug, Clone)]
pub struct SectionMeta {
    pub kind: u8,
    pub codec: u8,
    pub compressor: u8,
    pub recon_len: u32,
    pub comp_len: u32,
    pub crc32: u32,
}

#[derive(Debug, Clone)]
pub struct EncodedSection {
    pub meta: SectionMeta,
    pub payload: Vec<u8>,
}

#[derive(Debug, Clone)]
pub struct ParsedVBlock {
    pub index: u32,
    pub num_records: u32,
    pub digest: u64,
    pub offset: u64,
    pub comp_len: u64,
    pub sections: Vec<EncodedSection>,
}

#[derive(Debug, Clone)]
pub struct ParsedContainer {
    pub header: FileHeader,
    pub original_size: u64,
    pub record_count: u64,
    pub file_checksum: u64,
    pub orig_name: String,
    pub vblocks: Vec<ParsedVBlock>,
}

// ------------------------- 编码单个 VBlock -------------------------

fn encode_vblock(
    vblock_i: u32,
    num_records: u32,
    input: &[u8],
    fmt: &dyn FormatCodec,
    opts: &CompressOptions,
) -> GzResult<(Vec<u8>, u64)> {
    let sections = fmt.to_sections(input)?;
    let mut body = Vec::new();
    let mut digest_in = Vec::new();
    for sec in &sections {
        let codec = Codec::pick(&sec.data);
        let encoded = codec.encode(&sec.data)?;
        let (comp, payload) = opts.strategy.compress(&encoded, opts.level)?;
        digest_in.extend_from_slice(&sec.data);
        body.push(sec.kind);
        body.push(codec.id());
        body.push(comp.id());
        put_u32(&mut body, sec.data.len() as u32);
        put_u32(&mut body, payload.len() as u32);
        put_u32(&mut body, crc32(&payload));
        body.extend_from_slice(&payload);
    }
    let digest = xxh3(&digest_in);
    let mut vb = Vec::new();
    vb.extend_from_slice(VB_MAGIC);
    put_u32(&mut vb, vblock_i);
    put_u32(&mut vb, num_records);
    put_u64(&mut vb, digest);
    put_u16(&mut vb, sections.len() as u16);
    vb.extend_from_slice(&body);
    Ok((vb, digest))
}

// ------------------------- 流式压缩 -------------------------

pub fn compress_stream<R: Read, W: Write>(
    mut reader: R,
    mut writer: W,
    fmt: &dyn FormatCodec,
    opts: &CompressOptions,
    orig_name: &str,
) -> GzResult<Stats> {
    let threads = if opts.threads == 0 { rayon::current_num_threads() } else { opts.threads };

    // 头部
    let created_by = format!("genozip-rs {}", env!("CARGO_PKG_VERSION"));
    let mut head = Vec::new();
    head.extend_from_slice(MAGIC);
    put_u16(&mut head, FORMAT_VERSION);
    head.push(fmt.format_id());
    put_u16(&mut head, 0u16); // flags（保留）
    put_u32(&mut head, opts.vblock_bytes as u32);
    put_u16(&mut head, CODEC_VERSION);
    let (ref_present, ref_digest) = match &opts.reference {
        Some(r) => (1u8, r.digest()),
        None => (0u8, 0u64),
    };
    head.push(ref_present);
    put_u64(&mut head, ref_digest);
    // v3：可选内嵌参考（zstd 压缩的 FASTA），解压时无需外部 --reference。
    let embed = opts.reference.is_some() && opts.embed_reference;
    let ref_blob: Vec<u8> = if embed {
        let fasta = opts.reference.as_ref().unwrap().to_fasta();
        Compressor::Zstd.encode(&fasta, opts.level)?
    } else {
        Vec::new()
    };
    head.push(if embed { 1u8 } else { 0u8 });
    put_u64(&mut head, ref_blob.len() as u64);
    put_u16(&mut head, created_by.len() as u16);
    head.extend_from_slice(created_by.as_bytes());
    let hc = crc32(&head);
    put_u32(&mut head, hc);
    writer.write_all(&head)?;
    if embed {
        writer.write_all(&ref_blob)?;
    }

    let mut stats = Stats::default();
    let mut file_hash = Xxh3::new();
    let mut index: Vec<(u64, u64, u32, u64)> = Vec::new();
    let mut out_pos = head.len() as u64 + ref_blob.len() as u64;

    let pre = opts.vblock_bytes.saturating_add(1 << 16).min(1 << 26);
    let mut buf: Vec<u8> = Vec::with_capacity(pre);
    let mut scratch = vec![0u8; 1 << 16];
    let mut at_eof = false;
    let mut vb_i: u32 = 0;
    let mut batch: Vec<(u32, u32, Vec<u8>)> = Vec::new();

    loop {
        // 读取更多输入，尽量凑到一个可扫描的块
        if !at_eof && buf.len() < opts.vblock_bytes.saturating_add(1 << 16) {
            let n = reader.read(&mut scratch).map_err(GzError::Io)?;
            if n == 0 {
                at_eof = true;
            } else {
                buf.extend_from_slice(&scratch[..n]);
            }
        }
        let span = fmt.scan_vblock(&buf, opts.vblock_bytes, at_eof)?;
        if span.bytes == 0 {
            if at_eof {
                break;
            }
            continue; // 需要更多输入
        }
        let input = std::mem::take(&mut buf);
        let (input, rest) = input.split_at(span.bytes);
        let input = input.to_vec();
        buf = rest.to_vec();

        file_hash.update(&input);
        stats.original_size += input.len() as u64;
        stats.record_count += span.records as u64;

        batch.push((vb_i, span.records as u32, input));
        vb_i += 1;
        if batch.len() >= threads {
            flush_batch(&mut writer, &mut batch, fmt, opts, &mut index, &mut out_pos, &mut stats)?;
        }
        if at_eof && buf.is_empty() {
            break;
        }
    }
    if !batch.is_empty() {
        flush_batch(&mut writer, &mut batch, fmt, opts, &mut index, &mut out_pos, &mut stats)?;
    }

    // Footer
    let mut foot = Vec::new();
    foot.extend_from_slice(FT_MAGIC);
    put_u32(&mut foot, index.len() as u32);
    put_u64(&mut foot, stats.original_size);
    put_u64(&mut foot, stats.record_count);
    put_u64(&mut foot, if opts.checksum { file_hash.digest() } else { 0 });
    foot.push(if opts.checksum { 1 } else { 0 }); // checksum algo: 1=xxh3
    put_u16(&mut foot, orig_name.len() as u16);
    foot.extend_from_slice(orig_name.as_bytes());
    for (offset, comp_len, num_records, digest) in &index {
        put_u64(&mut foot, *offset);
        put_u64(&mut foot, *comp_len);
        put_u32(&mut foot, *num_records);
        put_u64(&mut foot, *digest);
    }
    let fc = crc32(&foot[4..]);
    put_u32(&mut foot, fc);
    writer.write_all(&foot)?;
    writer.flush()?;

    stats.compressed_size = out_pos + foot.len() as u64;
    stats.vblocks = index.len() as u64;
    stats.file_checksum = if opts.checksum { file_hash.digest() } else { 0 };
    Ok(stats)
}

fn flush_batch<W: Write>(
    writer: &mut W,
    batch: &mut Vec<(u32, u32, Vec<u8>)>,
    fmt: &dyn FormatCodec,
    opts: &CompressOptions,
    index: &mut Vec<(u64, u64, u32, u64)>,
    out_pos: &mut u64,
    stats: &mut Stats,
) -> GzResult<()> {
    // 并行编码，rayon 的 collect 保持输入顺序 → 输出确定性。
    let encoded: GzResult<Vec<(Vec<u8>, u64)>> = batch
        .par_iter()
        .map(|(i, recs, input)| encode_vblock(*i, *recs, input, fmt, opts))
        .collect();
    let encoded = encoded?;
    for ((i, recs, _input), (vb, digest)) in batch.drain(..).zip(encoded) {
        let _ = i;
        writer.write_all(&vb)?;
        index.push((*out_pos, vb.len() as u64, recs, digest));
        *out_pos += vb.len() as u64;
    }
    stats.vblocks = index.len() as u64;
    Ok(())
}

// ------------------------- 解析（不解码 payload） -------------------------

pub fn parse_container(container: &[u8]) -> GzResult<ParsedContainer> {
    let mut c = Cursor::new(container);
    c.magic(MAGIC)?;
    let format_version = c.u16()?;
    if !(2..=FORMAT_VERSION).contains(&format_version) {
        return Err(GzError::InvalidFile(format!("不支持的格式版本 {format_version}")));
    }
    let format_id = c.u8()?;
    let _flags = c.u16()?;
    let vblock_bytes = c.u32()?;
    let codec_version = c.u16()?;
    let ref_present = c.u8()? != 0;
    let ref_digest = c.u64()?;
    let (embed_ref, ref_comp_len) =
        if format_version >= 3 { (c.u8()? != 0, c.u64()?) } else { (false, 0u64) };
    let cb_len = c.u16()? as usize;
    let created_by = String::from_utf8_lossy(c.take(cb_len)?).to_string();
    let header_crc = c.u32()?;
    let head_end = c.pos - 4;
    if crc32(&container[..head_end]) != header_crc {
        return Err(GzError::Checksum {
            location: "header".into(),
            expected: header_crc,
            actual: crc32(&container[..head_end]),
        });
    }
    if embed_ref {
        // 跳过内嵌参考 blob（位于 header 之后、首个 VBlock 之前）。
        c.take(ref_comp_len as usize)?;
    }
    let header =
        FileHeader { format_id, vblock_bytes, codec_version, ref_present, ref_digest, created_by };

    let mut vblocks = Vec::new();
    loop {
        if container[c.pos..].starts_with(FT_MAGIC) {
            break;
        }
        let vb_start = c.pos as u64;
        c.magic(VB_MAGIC)?;
        let index = c.u32()?;
        let num_records = c.u32()?;
        let digest = c.u64()?;
        let section_count = c.u16()? as usize;
        let mut sections = Vec::with_capacity(section_count);
        for _ in 0..section_count {
            let kind = c.u8()?;
            let codec = c.u8()?;
            let compressor = c.u8()?;
            let recon_len = c.u32()?;
            let comp_len = c.u32()?;
            let crc = c.u32()?;
            let payload = c.take(comp_len as usize)?.to_vec();
            sections.push(EncodedSection {
                meta: SectionMeta { kind, codec, compressor, recon_len, comp_len, crc32: crc },
                payload,
            });
        }
        vblocks.push(ParsedVBlock {
            index,
            num_records,
            digest,
            offset: vb_start,
            comp_len: (c.pos as u64) - vb_start,
            sections,
        });
    }

    c.magic(FT_MAGIC)?;
    let crc_cover_start = c.pos;
    let vblock_count = c.u32()? as usize;
    let original_size = c.u64()?;
    let record_count = c.u64()?;
    let file_checksum = c.u64()?;
    let _checksum_algo = c.u8()?;
    let on_len = c.u16()? as usize;
    let orig_name = String::from_utf8_lossy(c.take(on_len)?).to_string();
    if vblock_count != vblocks.len() {
        return Err(GzError::InvalidFile(format!(
            "Footer 声明 {vblock_count} 个 VBlock, 实际 {}",
            vblocks.len()
        )));
    }
    for vb in vblocks.iter_mut() {
        let _offset = c.u64()?;
        let _comp_len = c.u64()?;
        let _num_records = c.u32()?;
        vb.digest = c.u64()?;
    }
    let crc_cover_end = c.pos;
    let footer_crc = c.u32()?;
    if crc32(&container[crc_cover_start..crc_cover_end]) != footer_crc {
        return Err(GzError::Checksum {
            location: "footer".into(),
            expected: footer_crc,
            actual: crc32(&container[crc_cover_start..crc_cover_end]),
        });
    }
    Ok(ParsedContainer { header, original_size, record_count, file_checksum, orig_name, vblocks })
}

// ------------------------- 流式解压 -------------------------

fn read_exact<R: Read>(r: &mut R, n: usize) -> GzResult<Vec<u8>> {
    let mut v = vec![0u8; n];
    r.read_exact(&mut v).map_err(GzError::Io)?;
    Ok(v)
}
fn rd_u16<R: Read>(r: &mut R) -> GzResult<u16> {
    let b = read_exact(r, 2)?;
    Ok(u16::from_le_bytes([b[0], b[1]]))
}
fn rd_u32<R: Read>(r: &mut R) -> GzResult<u32> {
    let b = read_exact(r, 4)?;
    Ok(u32::from_le_bytes(b.try_into().unwrap()))
}
fn rd_u64<R: Read>(r: &mut R) -> GzResult<u64> {
    let b = read_exact(r, 8)?;
    Ok(u64::from_le_bytes(b.try_into().unwrap()))
}

/// 流式解压：逐个 VBlock 读取→解码→写出，峰值内存约 `vblock_bytes`（不把整个文件读入内存）。
/// `reference` 用于解码 ART 差分编码的 BAM（容器头部标记了是否使用参考）。
pub fn decompress_stream<R: Read, W: Write>(
    mut reader: R,
    mut writer: W,
    reference: Option<std::sync::Arc<crate::reference::Reference>>,
) -> GzResult<Stats> {
    // 头部（累积字节以校验 crc）
    let mut head = Vec::new();
    let magic = read_exact(&mut reader, 4)?;
    head.extend_from_slice(&magic);
    if magic != MAGIC {
        return Err(GzError::InvalidFile("魔数不符（非 .grz 文件）".into()));
    }
    let format_version = rd_u16(&mut reader)?;
    head.extend_from_slice(&format_version.to_le_bytes());
    if !(2..=FORMAT_VERSION).contains(&format_version) {
        return Err(GzError::InvalidFile(format!("不支持的格式版本 {format_version}")));
    }
    let format_id = {
        let b = read_exact(&mut reader, 1)?;
        head.extend_from_slice(&b);
        b[0]
    };
    let flags = rd_u16(&mut reader)?;
    head.extend_from_slice(&flags.to_le_bytes());
    let vblock_bytes = rd_u32(&mut reader)?;
    head.extend_from_slice(&vblock_bytes.to_le_bytes());
    let codec_version = rd_u16(&mut reader)?;
    head.extend_from_slice(&codec_version.to_le_bytes());
    let ref_present = read_exact(&mut reader, 1)?[0] != 0;
    head.push(ref_present as u8);
    let ref_digest = rd_u64(&mut reader)?;
    head.extend_from_slice(&ref_digest.to_le_bytes());
    let (embed_ref, ref_comp_len) = if format_version >= 3 {
        let e = read_exact(&mut reader, 1)?[0] != 0;
        head.push(e as u8);
        let l = rd_u64(&mut reader)?;
        head.extend_from_slice(&l.to_le_bytes());
        (e, l)
    } else {
        (false, 0u64)
    };
    let cb_len = rd_u16(&mut reader)? as usize;
    head.extend_from_slice(&(cb_len as u16).to_le_bytes());
    let cb = read_exact(&mut reader, cb_len)?;
    head.extend_from_slice(&cb);
    let header_crc = rd_u32(&mut reader)?;
    if crc32(&head) != header_crc {
        return Err(GzError::Checksum {
            location: "header".into(),
            expected: header_crc,
            actual: crc32(&head),
        });
    }
    let _ = String::from_utf8_lossy(&cb);
    // 内嵌参考：从容器读取并解压构造 Reference（无需外部 --reference）；否则要求外部参考。
    let reference = if embed_ref {
        let blob = read_exact(&mut reader, ref_comp_len as usize)?;
        let fasta = Compressor::Zstd.decode(&blob)?;
        let r = std::sync::Arc::new(crate::reference::Reference::from_fasta(&fasta)?);
        if r.digest() != ref_digest {
            return Err(GzError::Integrity { expected: ref_digest, actual: r.digest() });
        }
        Some(r)
    } else {
        if ref_present {
            let r = reference.as_ref().ok_or_else(|| {
                GzError::NeedsReference("该 BAM 使用 ART 参考差分，解压需 --reference".into())
            })?;
            if r.digest() != ref_digest {
                return Err(GzError::Integrity { expected: ref_digest, actual: r.digest() });
            }
        }
        reference
    };
    let fmt = select_codec(format_id, ref_present, reference)?;

    let mut stats = Stats::default();
    let mut file_hash = Xxh3::new();
    let mut written = 0u64;
    let mut pending: Vec<u8> = Vec::new(); // 回退的最后 1 字节（处理文本末尾换行）
    let mut vb_count = 0u64;

    loop {
        let tag = read_exact(&mut reader, 4)?;
        if tag == FT_MAGIC {
            break;
        }
        if tag != VB_MAGIC {
            return Err(GzError::InvalidFile("VBlock/Footer 魔数错误".into()));
        }
        let _vblock_i = rd_u32(&mut reader)?;
        let num_records = rd_u32(&mut reader)?;
        let digest = rd_u64(&mut reader)?;
        let section_count = rd_u16(&mut reader)? as usize;
        let mut recon_sections = Vec::with_capacity(section_count);
        let mut digest_in = Vec::new();
        for _ in 0..section_count {
            let kind = read_exact(&mut reader, 1)?[0];
            let codec_id = read_exact(&mut reader, 1)?[0];
            let comp_id = read_exact(&mut reader, 1)?[0];
            let recon_len = rd_u32(&mut reader)?;
            let comp_len = rd_u32(&mut reader)?;
            let crc = rd_u32(&mut reader)?;
            let payload = read_exact(&mut reader, comp_len as usize)?;
            let actual = crc32(&payload);
            if actual != crc {
                return Err(GzError::Checksum {
                    location: format!("vblock {vb_count} section {kind}"),
                    expected: crc,
                    actual,
                });
            }
            let codec = Codec::from_id(codec_id)?;
            let comp = Compressor::from_id(comp_id)?;
            let coder_out = comp.decode(&payload)?;
            let recon = codec.decode(&coder_out, recon_len as usize)?;
            if recon.len() != recon_len as usize {
                return Err(GzError::InvalidFile(format!(
                    "vblock {vb_count} section {kind} recon 长度不符"
                )));
            }
            digest_in.extend_from_slice(&recon);
            recon_sections.push(SectionData { kind, data: recon });
        }
        if xxh3(&digest_in) != digest {
            return Err(GzError::Integrity { expected: digest, actual: xxh3(&digest_in) });
        }
        let bytes = fmt.from_sections(&recon_sections)?;
        // 合并 pending + bytes，回退最后 1 字节
        let mut chunk = std::mem::take(&mut pending);
        chunk.extend_from_slice(&bytes);
        if let Some(last) = chunk.pop() {
            file_hash.update(&chunk);
            writer.write_all(&chunk)?;
            written += chunk.len() as u64;
            pending = vec![last];
        } else {
            pending.clear();
        }
        stats.record_count += num_records as u64;
        vb_count += 1;
    }

    // Footer
    let vblock_count = rd_u32(&mut reader)? as usize;
    let original_size = rd_u64(&mut reader)?;
    let _record_count = rd_u64(&mut reader)?;
    let file_checksum = rd_u64(&mut reader)?;
    let _checksum_algo = read_exact(&mut reader, 1)?[0];
    let on_len = rd_u16(&mut reader)? as usize;
    let _orig_name = read_exact(&mut reader, on_len)?;
    // 索引（流式解压不依赖随机访问，读取并校验 crc）
    let idx_start = 4 /*count*/ + 8 + 8 + 8 + 1 + 2 + on_len; // 相对 footer 起点的偏移（不含 FT_MAGIC）
    let _ = idx_start;
    let mut foot_cover = Vec::new();
    foot_cover.extend_from_slice(&(vblock_count as u32).to_le_bytes());
    foot_cover.extend_from_slice(&original_size.to_le_bytes());
    foot_cover.extend_from_slice(&(_record_count).to_le_bytes());
    foot_cover.extend_from_slice(&file_checksum.to_le_bytes());
    foot_cover.push(_checksum_algo);
    foot_cover.extend_from_slice(&(on_len as u16).to_le_bytes());
    foot_cover.extend_from_slice(&_orig_name);
    if vblock_count as u64 != vb_count {
        return Err(GzError::InvalidFile(format!(
            "Footer VBlock 数 {vblock_count} != 实际 {vb_count}"
        )));
    }
    for _ in 0..vblock_count {
        let off = rd_u64(&mut reader)?;
        let cl = rd_u64(&mut reader)?;
        let nr = rd_u32(&mut reader)?;
        let dg = rd_u64(&mut reader)?;
        foot_cover.extend_from_slice(&off.to_le_bytes());
        foot_cover.extend_from_slice(&cl.to_le_bytes());
        foot_cover.extend_from_slice(&nr.to_le_bytes());
        foot_cover.extend_from_slice(&dg.to_le_bytes());
    }
    let footer_crc = rd_u32(&mut reader)?;
    if crc32(&foot_cover) != footer_crc {
        return Err(GzError::Checksum {
            location: "footer".into(),
            expected: footer_crc,
            actual: crc32(&foot_cover),
        });
    }

    // 末尾按 original_size 裁剪（文本可能多一个换行）
    while (written + pending.len() as u64) > original_size {
        if pending.last() == Some(&b'\n') {
            pending.pop();
        } else {
            break;
        }
    }
    if !pending.is_empty() {
        file_hash.update(&pending);
        writer.write_all(&pending)?;
        written += pending.len() as u64;
        pending.clear();
    }
    writer.flush()?;

    if written != original_size {
        return Err(GzError::Integrity { expected: original_size, actual: written });
    }
    if file_checksum != 0 && file_hash.digest() != file_checksum {
        return Err(GzError::Integrity { expected: file_checksum, actual: file_hash.digest() });
    }
    stats.original_size = original_size;
    stats.vblocks = vb_count;
    stats.file_checksum = file_checksum;
    Ok(stats)
}

// ------------------------- 非流式便捷封装（测试/小文件） -------------------------

pub fn compress(raw: &[u8], fmt: &dyn FormatCodec, opts: &CompressOptions) -> GzResult<Vec<u8>> {
    let mut out = Vec::new();
    compress_stream(raw, &mut out, fmt, opts, "")?;
    Ok(out)
}

pub fn decompress(container: &[u8]) -> GzResult<Vec<u8>> {
    let mut out = Vec::new();
    decompress_stream(container, &mut out, None)?;
    Ok(out)
}

// ------------------------- 校验 / 元数据 -------------------------

#[derive(Debug)]
pub struct VerifyReport {
    pub vblocks: usize,
    pub sections: usize,
    pub original_size: u64,
    pub record_count: u64,
}

pub fn verify(container: &[u8]) -> GzResult<VerifyReport> {
    verify_with(container, None)
}

/// 带参考的校验（ART 差分编码的 BAM 需要参考才能解码验证）。
pub fn verify_with(
    container: &[u8],
    reference: Option<std::sync::Arc<crate::reference::Reference>>,
) -> GzResult<VerifyReport> {
    let mut sink = std::io::sink();
    let stats = decompress_stream(container, &mut sink, reference)?;
    let parsed = parse_container(container)?;
    Ok(VerifyReport {
        vblocks: parsed.vblocks.len(),
        sections: parsed.vblocks.iter().map(|v| v.sections.len()).sum(),
        original_size: stats.original_size,
        record_count: stats.record_count,
    })
}

#[derive(Debug)]
pub struct FileMeta {
    pub format: &'static str,
    pub created_by: String,
    pub orig_name: String,
    pub codec_version: u16,
    pub vblock_bytes: u32,
    pub record_count: u64,
    pub original_size: u64,
    pub compressed_size: u64,
    pub ratio: f64,
    pub vblocks: usize,
    pub file_checksum: u64,
    pub section_breakdown: Vec<(u8, &'static str, &'static str, u32, u32)>,
}

pub fn info(container: &[u8]) -> GzResult<FileMeta> {
    let parsed = parse_container(container)?;
    let mut breakdown = Vec::new();
    if let Some(vb) = parsed.vblocks.first() {
        for s in &vb.sections {
            breakdown.push((
                s.meta.kind,
                codec_name(s.meta.codec),
                comp_name(s.meta.compressor),
                s.meta.recon_len,
                s.meta.comp_len,
            ));
        }
    }
    let original_size = parsed.original_size;
    let compressed_size = container.len() as u64;
    Ok(FileMeta {
        format: format_name(parsed.header.format_id),
        created_by: parsed.header.created_by.clone(),
        orig_name: parsed.orig_name.clone(),
        codec_version: parsed.header.codec_version,
        vblock_bytes: parsed.header.vblock_bytes,
        record_count: parsed.record_count,
        original_size,
        compressed_size,
        ratio: if compressed_size == 0 {
            0.0
        } else {
            original_size as f64 / compressed_size as f64
        },
        vblocks: parsed.vblocks.len(),
        file_checksum: parsed.file_checksum,
        section_breakdown: breakdown,
    })
}

// ------------------------- 格式注册表 -------------------------

pub fn format_from_id(id: u8) -> GzResult<Box<dyn FormatCodec>> {
    use crate::parse::{bam::Bam, fastq::Fastq, sam::Sam, vcf::Vcf};
    match id {
        FORMAT_FASTQ => Ok(Box::new(Fastq)),
        FORMAT_SAM => Ok(Box::new(Sam)),
        FORMAT_BAM => Ok(Box::new(Bam)),
        FORMAT_VCF => Ok(Box::new(Vcf)),
        _ => Err(GzError::UnsupportedFormat(format!("未知格式 id={id}"))),
    }
}

/// 依据格式与是否使用参考，选择具体编解码器（BAM 有 Bam / BamWithRef 两种）。
fn select_codec(
    id: u8,
    ref_present: bool,
    reference: Option<std::sync::Arc<crate::reference::Reference>>,
) -> GzResult<Box<dyn FormatCodec>> {
    if ref_present {
        let r = reference
            .ok_or_else(|| GzError::NeedsReference("ART 差分编码需要参考基因组".into()))?;
        match id {
            FORMAT_BAM => Ok(Box::new(crate::parse::bam::BamWithRef::new(r))),
            FORMAT_SAM => Ok(Box::new(crate::parse::sam::SamWithRef::new(r))),
            _ => format_from_id(id),
        }
    } else {
        format_from_id(id)
    }
}

pub fn format_name(id: u8) -> &'static str {
    match id {
        FORMAT_FASTQ => "FASTQ",
        FORMAT_SAM => "SAM",
        FORMAT_BAM => "BAM",
        FORMAT_VCF => "VCF",
        _ => "UNKNOWN",
    }
}

fn codec_name(id: u8) -> &'static str {
    match id {
        0 => "raw",
        1 => "delta",
        2 => "acgt2bit",
        3 => "fqz",
        _ => "?",
    }
}
fn comp_name(id: u8) -> &'static str {
    match id {
        0 => "stored",
        1 => "flate",
        2 => "brotli",
        3 => "lz4",
        4 => "zstd",
        _ => "?",
    }
}

// ------------------------- 并行流式解压（并行解码 + 并行 gzip member） -------------------------

type PlainMember = (Vec<u8>, Option<Vec<u8>>);

fn gzip_bytes(data: &[u8], level: u32) -> GzResult<Vec<u8>> {
    // libdeflate 的 gzip 压缩（标准 gzip 容器，gunzip/zcat/MultiGzDecoder 可读），
    // 比 flate2(miniz_oxide) 的 GzEncoder 快数倍，直接加速解压阶段的 gzip 重压缩。
    let lvl = libdeflater::CompressionLvl::new(level.clamp(1, 12) as i32)
        .unwrap_or_else(|_| libdeflater::CompressionLvl::fastest());
    let mut c = libdeflater::Compressor::new(lvl);
    let mut out = vec![0u8; c.gzip_compress_bound(data.len())];
    let n = c
        .gzip_compress(data, &mut out)
        .map_err(|e| GzError::Codec(format!("libdeflate gzip 压缩失败: {e:?}")))?;
    out.truncate(n);
    Ok(out)
}

struct RawSection {
    kind: u8,
    codec_id: u8,
    comp_id: u8,
    recon_len: u32,
    crc: u32,
    payload: Vec<u8>,
}

struct RawVBlock {
    num_records: u32,
    digest: u64,
    sections: Vec<RawSection>,
}

/// 解码一个已读取压缩字节的 VBlock → 该块明文字节（含 section crc32 与 vblock digest 校验）。
fn decode_raw_vblock(raw: &RawVBlock, fmt: &dyn FormatCodec) -> GzResult<Vec<u8>> {
    let mut recon_sections = Vec::with_capacity(raw.sections.len());
    let mut digest_in = Vec::new();
    for s in &raw.sections {
        let actual = crc32(&s.payload);
        if actual != s.crc {
            return Err(GzError::Checksum {
                location: format!("section {}", s.kind),
                expected: s.crc,
                actual,
            });
        }
        let codec = Codec::from_id(s.codec_id)?;
        let comp = Compressor::from_id(s.comp_id)?;
        let coder_out = comp.decode(&s.payload)?;
        let recon = codec.decode(&coder_out, s.recon_len as usize)?;
        if recon.len() != s.recon_len as usize {
            return Err(GzError::InvalidFile(format!("section {} recon 长度不符", s.kind)));
        }
        digest_in.extend_from_slice(&recon);
        recon_sections.push(SectionData { kind: s.kind, data: recon });
    }
    if xxh3(&digest_in) != raw.digest {
        return Err(GzError::Integrity { expected: raw.digest, actual: xxh3(&digest_in) });
    }
    fmt.from_sections(&recon_sections)
}

/// 并行解压：顺序读取 VBlock 压缩字节 → rayon 并行解码（+ 并行 gzip member）→ 按序写出。
///
/// - `gzip=true`：每个 VBlock 的明文独立压缩为一个 gzip member，输出为 **multi-member gzip**
///   （`gunzip`/`zcat`/`flate2::MultiGzDecoder` 可正常读取），解压吞吐随线程近线性扩展。
/// - `gzip=false`：并行解码后直接写出明文（plain，或喂给 BGZF writer）。
/// - 三级校验（section crc32、vblock xxh3、file xxh3）与串行 [`decompress_stream`] 完全一致，
///   输出明文字节级相同（含末尾换行按 `original_size` 裁剪）。
pub fn decompress_parallel<R: Read, W: Write>(
    mut reader: R,
    mut writer: W,
    reference: Option<Arc<crate::reference::Reference>>,
    threads: usize,
    level: u32,
    gzip: bool,
) -> GzResult<Stats> {
    // ---- 头部 ----
    let mut head = Vec::new();
    let magic = read_exact(&mut reader, 4)?;
    head.extend_from_slice(&magic);
    if magic != MAGIC {
        return Err(GzError::InvalidFile("魔数不符（非 .grz 文件）".into()));
    }
    let format_version = rd_u16(&mut reader)?;
    head.extend_from_slice(&format_version.to_le_bytes());
    if !(2..=FORMAT_VERSION).contains(&format_version) {
        return Err(GzError::InvalidFile(format!("不支持的格式版本 {format_version}")));
    }
    let format_id = {
        let b = read_exact(&mut reader, 1)?;
        head.push(b[0]);
        b[0]
    };
    let flags = rd_u16(&mut reader)?;
    head.extend_from_slice(&flags.to_le_bytes());
    let vblock_bytes = rd_u32(&mut reader)?;
    head.extend_from_slice(&vblock_bytes.to_le_bytes());
    let codec_version = rd_u16(&mut reader)?;
    head.extend_from_slice(&codec_version.to_le_bytes());
    let ref_present = read_exact(&mut reader, 1)?[0] != 0;
    head.push(ref_present as u8);
    let ref_digest = rd_u64(&mut reader)?;
    head.extend_from_slice(&ref_digest.to_le_bytes());
    let (embed_ref, ref_comp_len) = if format_version >= 3 {
        let e = read_exact(&mut reader, 1)?[0] != 0;
        head.push(e as u8);
        let l = rd_u64(&mut reader)?;
        head.extend_from_slice(&l.to_le_bytes());
        (e, l)
    } else {
        (false, 0u64)
    };
    let cb_len = rd_u16(&mut reader)? as usize;
    head.extend_from_slice(&(cb_len as u16).to_le_bytes());
    let cb = read_exact(&mut reader, cb_len)?;
    head.extend_from_slice(&cb);
    let header_crc = rd_u32(&mut reader)?;
    if crc32(&head) != header_crc {
        return Err(GzError::Checksum {
            location: "header".into(),
            expected: header_crc,
            actual: crc32(&head),
        });
    }
    // 内嵌参考：从容器读取并解压构造 Reference（无需外部 --reference）；否则要求外部参考。
    let reference = if embed_ref {
        let blob = read_exact(&mut reader, ref_comp_len as usize)?;
        let fasta = Compressor::Zstd.decode(&blob)?;
        let r = std::sync::Arc::new(crate::reference::Reference::from_fasta(&fasta)?);
        if r.digest() != ref_digest {
            return Err(GzError::Integrity { expected: ref_digest, actual: r.digest() });
        }
        Some(r)
    } else {
        if ref_present {
            let r = reference.as_ref().ok_or_else(|| {
                GzError::NeedsReference("该文件使用 ART 参考差分，解压需 --reference".into())
            })?;
            if r.digest() != ref_digest {
                return Err(GzError::Integrity { expected: ref_digest, actual: r.digest() });
            }
        }
        reference
    };
    let fmt = select_codec(format_id, ref_present, reference)?;
    let _ = (codec_version, vblock_bytes, flags);

    let threads = if threads == 0 { rayon::current_num_threads().max(1) } else { threads.max(1) };

    let mut stats = Stats::default();
    let mut file_hash = Xxh3::new();
    let mut written = 0u64;
    let mut vb_count = 0u64;
    let mut batch: Vec<RawVBlock> = Vec::new();
    // 延迟最后一个 VBlock 的明文，用于末尾换行裁剪（与串行 pending 语义一致）。
    let mut pending_tail: Option<(Vec<u8>, Option<Vec<u8>>)> = None;

    // 写出一个"确定非全局末尾"的 VBlock：先 flush 上一个 pending_tail。
    macro_rules! flush_plain {
        ($plain:expr, $member:expr, $nrec:expr) => {{
            stats.record_count += $nrec as u64;
            if let Some((pp, pm)) = pending_tail.replace(($plain, $member)) {
                let plen = pp.len();
                file_hash.update(&pp);
                let out = match pm {
                    Some(m) => m,
                    None => pp,
                };
                writer.write_all(&out)?;
                written += plen as u64;
            }
        }};
    }

    loop {
        let tag = read_exact(&mut reader, 4)?;
        if tag == FT_MAGIC {
            break;
        }
        if tag != VB_MAGIC {
            return Err(GzError::InvalidFile("VBlock/Footer 魔数错误".into()));
        }
        let _vblock_i = rd_u32(&mut reader)?;
        let num_records = rd_u32(&mut reader)?;
        let digest = rd_u64(&mut reader)?;
        let section_count = rd_u16(&mut reader)? as usize;
        let mut sections = Vec::with_capacity(section_count);
        for _ in 0..section_count {
            let kind = read_exact(&mut reader, 1)?[0];
            let codec_id = read_exact(&mut reader, 1)?[0];
            let comp_id = read_exact(&mut reader, 1)?[0];
            let recon_len = rd_u32(&mut reader)?;
            let comp_len = rd_u32(&mut reader)?;
            let crc = rd_u32(&mut reader)?;
            let payload = read_exact(&mut reader, comp_len as usize)?;
            sections.push(RawSection { kind, codec_id, comp_id, recon_len, crc, payload });
        }
        batch.push(RawVBlock { num_records, digest, sections });
        vb_count += 1;
        if batch.len() >= threads {
            let decoded: Vec<GzResult<PlainMember>> = batch
                .par_iter()
                .map(|rb| {
                    let plain = decode_raw_vblock(rb, &*fmt)?;
                    let member = if gzip { Some(gzip_bytes(&plain, level)?) } else { None };
                    Ok((plain, member))
                })
                .collect();
            for (i, d) in decoded.into_iter().enumerate() {
                let nrec = batch[i].num_records;
                let (plain, member) = d?;
                flush_plain!(plain, member, nrec);
            }
            batch.clear();
        }
    }

    // ---- Footer ----
    let vblock_count = rd_u32(&mut reader)? as usize;
    let original_size = rd_u64(&mut reader)?;
    let _record_count = rd_u64(&mut reader)?;
    let file_checksum = rd_u64(&mut reader)?;
    let checksum_algo = read_exact(&mut reader, 1)?[0];
    let on_len = rd_u16(&mut reader)? as usize;
    let orig_name = read_exact(&mut reader, on_len)?;
    let mut foot_cover = Vec::new();
    foot_cover.extend_from_slice(&(vblock_count as u32).to_le_bytes());
    foot_cover.extend_from_slice(&original_size.to_le_bytes());
    foot_cover.extend_from_slice(&(_record_count).to_le_bytes());
    foot_cover.extend_from_slice(&file_checksum.to_le_bytes());
    foot_cover.push(checksum_algo);
    foot_cover.extend_from_slice(&(on_len as u16).to_le_bytes());
    foot_cover.extend_from_slice(&orig_name);
    if vblock_count as u64 != vb_count {
        return Err(GzError::InvalidFile(format!(
            "Footer VBlock 数 {vblock_count} != 实际 {vb_count}"
        )));
    }
    for _ in 0..vblock_count {
        let off = rd_u64(&mut reader)?;
        let cl = rd_u64(&mut reader)?;
        let nr = rd_u32(&mut reader)?;
        let dg = rd_u64(&mut reader)?;
        foot_cover.extend_from_slice(&off.to_le_bytes());
        foot_cover.extend_from_slice(&cl.to_le_bytes());
        foot_cover.extend_from_slice(&nr.to_le_bytes());
        foot_cover.extend_from_slice(&dg.to_le_bytes());
    }
    let footer_crc = rd_u32(&mut reader)?;
    if crc32(&foot_cover) != footer_crc {
        return Err(GzError::Checksum {
            location: "footer".into(),
            expected: footer_crc,
            actual: crc32(&foot_cover),
        });
    }

    // 处理未满一批的尾巴
    if !batch.is_empty() {
        let decoded: Vec<GzResult<PlainMember>> = batch
            .par_iter()
            .map(|rb| {
                let plain = decode_raw_vblock(rb, &*fmt)?;
                let member = if gzip { Some(gzip_bytes(&plain, level)?) } else { None };
                Ok((plain, member))
            })
            .collect();
        for (i, d) in decoded.into_iter().enumerate() {
            let nrec = batch[i].num_records;
            let (plain, member) = d?;
            flush_plain!(plain, member, nrec);
        }
        batch.clear();
    }

    // 最后一个 VBlock：按 original_size 裁剪末尾多余换行，再写出。
    if let Some((mut plain, _member)) = pending_tail.take() {
        while (written + plain.len() as u64) > original_size {
            if plain.last() == Some(&b'\n') {
                plain.pop();
            } else {
                break;
            }
        }
        let plen = plain.len();
        file_hash.update(&plain);
        let out = if gzip { gzip_bytes(&plain, level)? } else { plain };
        writer.write_all(&out)?;
        written += plen as u64;
    }
    writer.flush()?;

    if written != original_size {
        return Err(GzError::Integrity { expected: original_size, actual: written });
    }
    if file_checksum != 0 && file_hash.digest() != file_checksum {
        return Err(GzError::Integrity { expected: file_checksum, actual: file_hash.digest() });
    }
    stats.original_size = original_size;
    stats.vblocks = vb_count;
    stats.file_checksum = file_checksum;
    Ok(stats)
}

// ------------------------- paired-end FASTQ（R1+R2 单容器） -------------------------
//
// 设计：**外层封装两个完整单流 .grz 子容器**，零破坏复用全部压缩/解压/三级校验逻辑，
// 且与旧单流 .grz 完全向后兼容（magic 不同：`GRNZP` vs `GRNZ`）。
//
// 布局：
//   `GRNZP | ver u16 | n1len u16 | name1 | n2len u16 | name2 | len1 u64 | len2 u64 | crc32 | grz1 | grz2`
//   crc32 覆盖 `ver..len2`（元数据）；grz1/grz2 各自内部已有三级校验。

pub const PAIRED_MAGIC: &[u8; 5] = b"GRNZP";
pub const PAIRED_VERSION: u16 = 1;

#[derive(Debug, Clone, Default)]
pub struct PairedMeta {
    pub name1: String,
    pub name2: String,
}

#[derive(Debug, Clone, Default)]
pub struct PairedStats {
    pub meta: PairedMeta,
    pub r1: Stats,
    pub r2: Stats,
}

/// 把两个 FASTQ 明文（已解码为文本）分别压缩为子 .grz，封装进单个 paired 容器。
pub fn compress_paired<W: Write>(
    r1: &[u8],
    r2: &[u8],
    mut writer: W,
    fmt: &dyn FormatCodec,
    opts: &CompressOptions,
    name1: &str,
    name2: &str,
) -> GzResult<PairedStats> {
    let mut g1 = Vec::new();
    let s1 = compress_stream(r1, &mut g1, fmt, opts, name1)?;
    let mut g2 = Vec::new();
    let s2 = compress_stream(r2, &mut g2, fmt, opts, name2)?;

    let mut meta = Vec::new();
    put_u16(&mut meta, PAIRED_VERSION);
    put_u16(&mut meta, name1.len() as u16);
    meta.extend_from_slice(name1.as_bytes());
    put_u16(&mut meta, name2.len() as u16);
    meta.extend_from_slice(name2.as_bytes());
    put_u64(&mut meta, g1.len() as u64);
    put_u64(&mut meta, g2.len() as u64);
    let crc = crc32(&meta);

    writer.write_all(PAIRED_MAGIC)?;
    writer.write_all(&meta)?;
    writer.write_all(&crc.to_le_bytes())?;
    writer.write_all(&g1)?;
    writer.write_all(&g2)?;
    writer.flush()?;
    Ok(PairedStats {
        meta: PairedMeta { name1: name1.to_string(), name2: name2.to_string() },
        r1: s1,
        r2: s2,
    })
}

/// 流式 paired 压缩：两个输入 reader 直接喂 `compress_stream` 顺序写入可 seek 的 writer，
/// 事后 seek 回填 `len1/len2/crc`。**不把明文或子容器整体驻留内存**（峰值 ≈ `threads×vblock`）。
///
/// 要求 `W: Write + Seek`（如 `File`）；不支持管道/stdout。
pub fn compress_paired_stream<R1: Read, R2: Read, W: Write + Seek>(
    r1: R1,
    r2: R2,
    mut w: W,
    fmt: &dyn FormatCodec,
    opts: &CompressOptions,
    name1: &str,
    name2: &str,
) -> GzResult<PairedStats> {
    w.write_all(PAIRED_MAGIC)?;

    let mut head = Vec::new();
    put_u16(&mut head, PAIRED_VERSION);
    put_u16(&mut head, name1.len() as u16);
    head.extend_from_slice(name1.as_bytes());
    put_u16(&mut head, name2.len() as u16);
    head.extend_from_slice(name2.as_bytes());
    w.write_all(&head)?;

    let len1_off = w.stream_position()?;
    w.write_all(&0u64.to_le_bytes())?; // len1 占位
    w.write_all(&0u64.to_le_bytes())?; // len2 占位
    let crc_off = w.stream_position()?;
    w.write_all(&0u32.to_le_bytes())?; // crc 占位
    let grz1_start = w.stream_position()?;

    let s1 = compress_stream(r1, &mut w, fmt, opts, name1)?;
    let grz2_start = w.stream_position()?;
    let len1 = grz2_start - grz1_start;

    let s2 = compress_stream(r2, &mut w, fmt, opts, name2)?;
    let end = w.stream_position()?;
    let len2 = end - grz2_start;

    // 回填 len1/len2
    w.seek(SeekFrom::Start(len1_off))?;
    w.write_all(&len1.to_le_bytes())?;
    w.write_all(&len2.to_le_bytes())?;
    // 重算并回填 crc（覆盖 ver..len2 的元数据；内存构造，无需回读文件）
    let mut meta = Vec::new();
    put_u16(&mut meta, PAIRED_VERSION);
    put_u16(&mut meta, name1.len() as u16);
    meta.extend_from_slice(name1.as_bytes());
    put_u16(&mut meta, name2.len() as u16);
    meta.extend_from_slice(name2.as_bytes());
    put_u64(&mut meta, len1);
    put_u64(&mut meta, len2);
    let crc = crc32(&meta);
    w.seek(SeekFrom::Start(crc_off))?;
    w.write_all(&crc.to_le_bytes())?;
    w.flush()?;

    Ok(PairedStats {
        meta: PairedMeta { name1: name1.to_string(), name2: name2.to_string() },
        r1: s1,
        r2: s2,
    })
}

/// 只读取并校验 paired 头部，返回元数据与两个子容器字节长度（不读取子容器体）。
pub fn read_paired_header<R: Read>(reader: &mut R) -> GzResult<(PairedMeta, usize, usize)> {
    let magic = read_exact(reader, 5)?;
    if magic != PAIRED_MAGIC {
        return Err(GzError::InvalidFile("非 paired 容器（magic 不符）".into()));
    }
    let ver = rd_u16(reader)?;
    if ver != PAIRED_VERSION {
        return Err(GzError::InvalidFile(format!("不支持的 paired 版本 {ver}")));
    }
    let n1len = rd_u16(reader)? as usize;
    let name1 = read_exact(reader, n1len)?;
    let n2len = rd_u16(reader)? as usize;
    let name2 = read_exact(reader, n2len)?;
    let len1 = rd_u64(reader)? as usize;
    let len2 = rd_u64(reader)? as usize;
    let crc = rd_u32(reader)?;

    let mut meta = Vec::new();
    put_u16(&mut meta, ver);
    put_u16(&mut meta, n1len as u16);
    meta.extend_from_slice(&name1);
    put_u16(&mut meta, n2len as u16);
    meta.extend_from_slice(&name2);
    put_u64(&mut meta, len1 as u64);
    put_u64(&mut meta, len2 as u64);
    if crc32(&meta) != crc {
        return Err(GzError::Checksum {
            location: "paired-meta".into(),
            expected: crc,
            actual: crc32(&meta),
        });
    }
    Ok((
        PairedMeta {
            name1: String::from_utf8_lossy(&name1).to_string(),
            name2: String::from_utf8_lossy(&name2).to_string(),
        },
        len1,
        len2,
    ))
}

/// 解析 paired 容器：头部 + 两个子 .grz 字节（全量，供测试/小文件）。
pub fn decompress_paired<R: Read>(mut reader: R) -> GzResult<(PairedMeta, Vec<u8>, Vec<u8>)> {
    let (meta, len1, len2) = read_paired_header(&mut reader)?;
    let g1 = read_exact(&mut reader, len1)?;
    let g2 = read_exact(&mut reader, len2)?;
    Ok((meta, g1, g2))
}

/// 只读取并校验单流容器头部（不解码 VBlock），供流式解压前 peek 格式。
#[derive(Debug, Clone)]
pub struct HeaderInfo {
    pub format_id: u8,
    pub vblock_bytes: u32,
    pub codec_version: u16,
    pub ref_present: bool,
    pub ref_digest: u64,
    pub embed_ref: bool,
    pub ref_comp_len: u64,
    pub created_by: String,
}

pub fn read_header<R: Read>(reader: &mut R) -> GzResult<HeaderInfo> {
    let magic = read_exact(reader, 4)?;
    if magic != MAGIC {
        return Err(GzError::InvalidFile("魔数不符（非 .grz 文件）".into()));
    }
    let format_version = rd_u16(reader)?;
    if !(2..=FORMAT_VERSION).contains(&format_version) {
        return Err(GzError::InvalidFile(format!("不支持的格式版本 {format_version}")));
    }
    let format_id = read_exact(reader, 1)?[0];
    let flags = rd_u16(reader)?;
    let vblock_bytes = rd_u32(reader)?;
    let codec_version = rd_u16(reader)?;
    let ref_present = read_exact(reader, 1)?[0] != 0;
    let ref_digest = rd_u64(reader)?;
    let (embed_ref, ref_comp_len) = if format_version >= 3 {
        let e = read_exact(reader, 1)?[0] != 0;
        let l = rd_u64(reader)?;
        (e, l)
    } else {
        (false, 0u64)
    };
    let cb_len = rd_u16(reader)? as usize;
    let cb = read_exact(reader, cb_len)?;
    let header_crc = rd_u32(reader)?;
    let mut hb = Vec::new();
    hb.extend_from_slice(&magic);
    hb.extend_from_slice(&format_version.to_le_bytes());
    hb.push(format_id);
    hb.extend_from_slice(&flags.to_le_bytes());
    hb.extend_from_slice(&vblock_bytes.to_le_bytes());
    hb.extend_from_slice(&codec_version.to_le_bytes());
    hb.push(ref_present as u8);
    hb.extend_from_slice(&ref_digest.to_le_bytes());
    if format_version >= 3 {
        hb.push(embed_ref as u8);
        hb.extend_from_slice(&ref_comp_len.to_le_bytes());
    }
    hb.extend_from_slice(&(cb_len as u16).to_le_bytes());
    hb.extend_from_slice(&cb);
    if crc32(&hb) != header_crc {
        return Err(GzError::Checksum {
            location: "header".into(),
            expected: header_crc,
            actual: crc32(&hb),
        });
    }
    Ok(HeaderInfo {
        format_id,
        vblock_bytes,
        codec_version,
        ref_present,
        ref_digest,
        embed_ref,
        ref_comp_len,
        created_by: String::from_utf8_lossy(&cb).to_string(),
    })
}
