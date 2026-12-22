//! 容器格式层：自研 .grz 文件布局 + **流式**压缩/解压/校验/元数据编排 + rayon 并行分块。
//!
//! 借鉴 genozip 分层（文件 → VBlock → 字段 Section → 专用 coder → 通用压缩 → 分块摘要 → Footer 索引），
//! 但字节布局**原创**，不与 genozip 兼容。压缩器按 VBlock 流式处理，在途批次有界
//! （[`COMPRESS_WINDOW_MAX`]，见 [`compress_stream`]），峰值内存约 `min(threads, 窗口) × vblock_bytes × ~10`
//! （系数为各压缩器工作区），不会把整个文件读入内存。
use crate::coder::Codec;
use crate::compress::{Compressor, Strategy};
use crate::error::{GzError, GzResult};
use crate::parse::fastq::Fastq;
use crate::parse::{FormatCodec, SectionData};
use md5::Digest as _;
use rayon::prelude::*;
use std::collections::HashMap;
use std::io::{BufRead, BufReader, Read, Seek, SeekFrom, Write};
use std::sync::Arc;
use xxhash_rust::xxh3::Xxh3;

pub const MAGIC: &[u8; 4] = b"GRNZ";
pub const VB_MAGIC: &[u8; 4] = b"VB01";
pub const FT_MAGIC: &[u8; 4] = b"GFTR";
pub const FORMAT_VERSION: u16 = 3;
pub const CODEC_VERSION: u16 = 1;
/// R6 探测子段上限（字节）：probe-then-fix 的首块探测只在此前缀上做，
/// 使探测成本与 vblock 尺寸解耦（见 compress_stream 探测处注释）。
pub const PROBE_SAMPLE_BYTES: usize = 1 << 20;

pub const FORMAT_FASTQ: u8 = 1;
pub const FORMAT_SAM: u8 = 2;
pub const FORMAT_BAM: u8 = 3;
pub const FORMAT_VCF: u8 = 4;
/// 原始字节流直通（--gz-identity）：不做格式解析，解压还原原文件字节。
pub const FORMAT_RAW: u8 = 5;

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
    /// 选择器模式（内部字段；独立 probe-then-fix 用户旗标已于 2026-12-15 撤销）：首块探测
    /// 各 section 的最优压缩器、后续块单路编码，省去逐块全评估。由 main 按输入形态/
    /// 规模置位：非 BAM 与 >1GiB 恒开；BAM ≤1GiB 关（逐块全评估、比率最优）。
    pub fast: bool,
    /// `--best`（2026-12-15 前名 `--max-ratio`）：把 LZMA 纳入默认候选集（最慢、最吃内存，但列式数据比率最优）。
    /// **默认关闭**：仅用便宜编码器（Flate/Brotli/Lz4/Zstd/Bzip2 + QUAL/TAGS 的 bsc、SEQ 的 DnaCtx）。
    /// 实测（2026-12-12，见 docs/GRZ_PROMPT.md）：默认去 LZMA 使 mouse 压缩 10.4→3.2s、
    /// 内存 886→504MB；vcf/bam/orf 比率代价 ≤2.1%，速度/内存追平 genozip。
    /// LZMA 的比率收益只集中在少数段（mouse SEQ、bam blob）——那些场景才需要显式开此档。
    pub best: bool,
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
            fast: false,
            best: false,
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
    /// 内容物（明文）md5：压缩端 = 输入明文流的 md5（等价 `zcat 原文件.gz | md5sum`）；
    /// 解压端 = 写出明文的 md5。用于生成/核对 `.grz.md5` 分发清单。
    pub content_md5: [u8; 16],
}

/// 16 字节 md5 的十六进制小写表示。
pub fn md5_hex(bytes: &[u8; 16]) -> String {
    bytes.iter().map(|b| format!("{b:02x}")).collect()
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

/// 该 section 是否值得作为 libbsc（上下文混合）候选参与择优。
///
/// libbsc 在 QUAL/TAGS 这类高熵列上大赢（rn_sample 实测 QUAL −16.7%、TAGS −9.7%），
/// 但在 SEQ/READ_NAME 等字典型列上不如 LZMA，且 libbsc 是最慢的压缩器——在不占优的段上
/// 跑它是纯耗时，故按 section kind 门控。各格式 kind 编号互不重叠（BAM 50–66、FASTQ 1–5、
/// SAM 30–42），联合匹配安全；VCF 暂不纳入（其 QUAL 为单一浮点列、低熵收益小）。
fn bsc_eligible(kind: u8) -> bool {
    use crate::parse::{bam::bam_section, fq_section, sam::sam_section};
    matches!(
        kind,
        bam_section::QUAL
            | bam_section::TAGS
            | bam_section::READ_NAME_TMPL
            | bam_section::SEQ_PACKED
            | bam_section::SEQ_TMPL
            | bam_section::CIGAR
            | bam_section::TLEN
            | bam_section::POS
            | bam_section::NEXT_POS
            | bam_section::NEXT_POS_MATE
            | fq_section::QUAL
            | sam_section::QUAL
            | sam_section::TAGS
    )
}

/// 对一个 section 的原始数据评估候选 (codec, compressor) 组合，返回最优。
/// 候选集：`Codec::pick` 的变换 × 各压缩器 + (Raw, Lzma)——
/// 列式原始字节对 LZMA 更友好（实测 ORF SEQ：raw+LZMA-9e 3.0MB vs 2bit+brotli 5.79MB）。
/// probe-then-fix 时 winners 提供首块探测的胜者组合（单路，免重复试探）。
fn compress_section_candidates(
    data: &[u8],
    kind: u8,
    strategy: &Strategy,
    winners: Option<&HashMap<u8, (Codec, Compressor)>>,
    level: u32,
    best_tier: bool,
) -> GzResult<(Codec, Compressor, Vec<u8>)> {
    // probe-then-fix：探测记录的胜者组合，单路编码
    if let Some(&(codec, comp)) = winners.and_then(|m| m.get(&kind)) {
        let transformed = codec.encode(data)?;
        let payload = comp.encode(&transformed, level)?;
        return Ok((codec, comp, payload));
    }
    match strategy {
        Strategy::Fixed(comp) => {
            let codec = Codec::pick(data);
            let transformed = codec.encode(data)?;
            let payload = comp.encode(&transformed, level)?;
            Ok((codec, *comp, payload))
        }
        Strategy::Auto => {
            let picked = Codec::pick(data);
            // 候选：(picked × 各压缩器) + (Raw, Lzma)。
            // 实测（6 组数据）：按形态补充 Delta/Raw codec 候选零收益、耗时 +30%，已回退。
            // LZMA 慢于其他候选，但比率在列式数据上最优；
            // 档位由 level 决定（默认 6——9e 单流内存 ~700MB，并行不可行）。
            let mut best: Option<(Codec, Compressor, Vec<u8>)> = None;
            let mut consider = |codec: Codec, comp: Compressor| -> GzResult<()> {
                let transformed = codec.encode(data)?;
                let payload = comp.encode(&transformed, level)?;
                if best.as_ref().map_or(true, |(_, _, p)| payload.len() < p.len()) {
                    best = Some((codec, comp, payload));
                }
                Ok(())
            };
            for comp in [
                Compressor::Stored,
                Compressor::Flate,
                Compressor::Brotli,
                Compressor::Lz4,
                Compressor::Zstd,
                Compressor::Lzma,
                Compressor::Bzip2,
            ] {
                // 默认（未开 --best）跳过 LZMA：实测它是速度/内存主因，
                // 而比率收益集中在少数段（mouse SEQ +15.9%、bam blob +12.8%），
                // 其余段近乎白烧（vcf 全文件只值 2.9KB 却吃 1.9s+360MB）。
                if !best_tier && comp == Compressor::Lzma {
                    continue;
                }
                consider(picked, comp)?;
            }
            // (Raw, Lzma)：跳过 codec 变换，原始 section 字节直接进 LZMA。
            // picked==Raw 时上面循环已试过同一输入——再跑一遍是字节级重复劳动
            // （输出相同、择优用严格小于、永不替换），可证明纯浪费，跳过。
            // 实测（插桩，rep.bam）：44.6% 的段 picked==Raw；LZMA 占压缩 CPU ~68%。
            // 同样受 --best 门控（默认关）。
            if picked != Codec::Raw && best_tier {
                consider(Codec::Raw, Compressor::Lzma)?;
            }
            // libbsc（上下文混合）：仅 QUAL/TAGS 这类高熵列尝试（见 [`bsc_eligible`]）。
            // 喂原始 section 字节：libbsc 内部建模已涵盖差分变换，实测 raw ≥ delta。
            if bsc_eligible(kind) {
                consider(Codec::Raw, Compressor::Bsc)?;
            }
            // SEQ 专用模型（T2.3）：仅 4-bit 打包 SEQ（SEQ_PACKED）——nibble 即碱基流，模型直接适用。
            // 实测（rep.bam）：长程重复结构上局部上下文弱于 LZMA 匹配；作为候选参与择优，
            // 管线逐文件裁决（严格小于比较：模型输则选择不变、输出不变）。
            if kind == crate::parse::bam::bam_section::SEQ_PACKED {
                consider(Codec::Raw, Compressor::DnaCtx)?;
            }
            Ok(best.expect("候选非空"))
        }
    }
}

/// probe-then-fix 探测：对一个块逐 section 评估候选组合，记录 kind → 胜者 (codec, compressor)。
/// `mate` 非空时用 paired section（R2 侧），保证探测的是实际会编码的 section 形态。
fn probe_selectors(
    block: &[u8],
    mate: Option<&[u8]>,
    fmt: &dyn FormatCodec,
    opts: &CompressOptions,
) -> GzResult<HashMap<u8, (Codec, Compressor)>> {
    let sections = match mate {
        Some(m) => fmt.to_sections_paired(block, m)?,
        None => fmt.to_sections(block)?,
    };
    let mut winners = HashMap::with_capacity(sections.len());
    for sec in &sections {
        let (codec, comp, _) =
            compress_section_candidates(&sec.data, sec.kind, &opts.strategy, None, opts.level, opts.best)?;
        winners.insert(sec.kind, (codec, comp));
    }
    Ok(winners)
}

fn encode_vblock(
    vblock_i: u32,
    num_records: u32,
    input: &[u8],
    fmt: &dyn FormatCodec,
    opts: &CompressOptions,
    winners: Option<&HashMap<u8, (Codec, Compressor)>>,
) -> GzResult<(Vec<u8>, u64)> {
    let sections = fmt.to_sections(input)?;
    let nsections = sections.len();
    let mut body = Vec::new();
    // 分块 digest：XXH3 流式 `update` 与「把全部 section 连接后一次性摘要」逐位等价
    // （见 tests 的 xxh3_stream_eq_concat），因此可省掉旧实现里的 `digest_in` 全块
    // 副本——16MB VBlock 下每个并行 worker 少 16MB 峰值（32 线程即 512MB）。
    let mut hx = Xxh3::new();
    for sec in sections {
        let (codec, comp, payload) =
            compress_section_candidates(&sec.data, sec.kind, &opts.strategy, winners, opts.level, opts.best)?;
        hx.update(&sec.data);
        body.push(sec.kind);
        body.push(codec.id());
        body.push(comp.id());
        put_u32(&mut body, sec.data.len() as u32);
        put_u32(&mut body, payload.len() as u32);
        put_u32(&mut body, crc32(&payload));
        body.extend_from_slice(&payload);
    }
    let digest = hx.digest();
    let mut vb = Vec::new();
    vb.extend_from_slice(VB_MAGIC);
    put_u32(&mut vb, vblock_i);
    put_u32(&mut vb, num_records);
    put_u64(&mut vb, digest);
    put_u16(&mut vb, nsections as u16);
    vb.extend_from_slice(&body);
    Ok((vb, digest))
}

// ------------------------- 流式压缩 -------------------------

/// 压缩侧在途 VBlock 批次上限（R7-3）。
///
/// 旧实现按 `batch.len() >= threads` 攒批：32 线程 × 16MB VBlock = 531MB 明文一次驻留，
/// 叠加各 worker 的压缩器工作区（libbsc/zstd/brotli 各约 5–10× 段长）后，big_mouse 压缩
/// 峰值 RSS 2.6–2.9GB、约 100 万次缺页 → sys 19–32s。窗口取 8 实测 RSS 1.29GB、sys 3.0s，
/// 且 wall 同时下降（编码与读/摘要重叠）。峰值内存 ≈ 窗口 × VBlock × ~10。
const COMPRESS_WINDOW_MAX: usize = 8;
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
    let mut content_md5 = md5::Md5::new();
    let mut index: Vec<(u64, u64, u32, u64)> = Vec::new();
    let mut out_pos = head.len() as u64 + ref_blob.len() as u64;

    let scan_threshold = opts.vblock_bytes.saturating_add(1 << 16);
    let pre = scan_threshold.min(1 << 26);
    let mut buf: Vec<u8> = Vec::with_capacity(pre);
    let mut scratch = vec![0u8; 1 << 16];
    let mut at_eof = false;
    let mut vb_i: u32 = 0;
    let mut batch: Vec<(u32, u32, Vec<u8>)> = Vec::new();
    // probe-then-fix 选择器：首块探测出的 kind→胜者压缩器（只读，供后续块单路编码）。
    let mut winners: Option<HashMap<u8, (Codec, Compressor)>> = None;
    let window = threads.clamp(1, COMPRESS_WINDOW_MAX);
    // 分阶段计时（GRZ_TIMING=1 时输出；常规运行近零开销）
    let timing = std::env::var_os("GRZ_TIMING").is_some();
    let t_start = std::time::Instant::now();
    let mut t_scan = std::time::Duration::ZERO;
    let mut t_probe = std::time::Duration::ZERO;
    let mut t_hash = std::time::Duration::ZERO;
    let mut t_harvest = std::time::Duration::ZERO;
    // B2（R5 归因）：other 相细分——read = 补料循环（BufReader→MultiGzDecoder 串行
    // inflate→文件）；copy = 块边界切分的 to_vec 拷贝。resid = 其余循环开销。
    let mut t_read = std::time::Duration::ZERO;
    let mut t_copy = std::time::Duration::ZERO;

    // R7-3 流水线：**至多一批在途**。旧 flush_batch 是同步屏障——主线程读+扫+md5
    // （big_mouse 实测串行 2.7s，其中 md5/xxh3 1.2s）与并行编码（2.1s）相加。现在编码在
    // 后台线程里跑（同一个 rayon 池），主线程继续读/扫/摘要攒下一批；批次结果按 FIFO
    // 收割后写出 → 写出顺序、Footer 索引与 .grz 字节完全不变。
    let scope = std::thread::scope(|s| -> GzResult<()> {
        let mut inflight: Option<InFlightBatch<'_>> = None;
        macro_rules! dispatch {
            () => {
                if !batch.is_empty() {
                    let recs: Vec<(u32, u32)> = batch.iter().map(|(i, r, _)| (*i, *r)).collect();
                    let enc_batch = std::mem::take(&mut batch);
                    // winners 只在首块探测时建立、之后只读；按值克隆（≤10 个 Copy 枚举，
                    // 每批一次）避免跨线程借用与首块赋值的生命周期冲突。
                    let w = winners.clone();
                    // 先收割上一批（唯一的阻塞点），再派出新批 → 读/摘要与编码重叠。
                    let t_w = std::time::Instant::now();
                    if let Some((prev_recs, prev)) = inflight.take() {
                        harvest_batch(prev, prev_recs, &mut writer, &mut index, &mut out_pos, &mut stats)?;
                    }
                    t_harvest += t_w.elapsed();
                    inflight =
                        Some((recs, s.spawn(move || encode_batch(&enc_batch, fmt, opts, w.as_ref()))));
                }
            };
        }

        loop {
            // R1（填-扫分离）：缓冲填满到 scan_threshold 再扫。旧逻辑每轮补 64KB 后
            // 就从偏移 0 全缓冲重扫（scan_vblock 对部分缓冲一律返回 0），每块总扫描量
            // = vblock²/128KB（4MB 档 32× 冗余），实测串行 scan 曾占大 FASTQ wall 的
            // 55–62%。三个 scan（FASTQ/文本/BAM）都取「越过 max_bytes 的第一个记录
            // 边界」，span 与多余尾部缓冲无关 → 输出字节级不变。
            let t_r = std::time::Instant::now();
            while !at_eof && buf.len() < scan_threshold {
                let n = reader.read(&mut scratch).map_err(GzError::Io)?;
                if n == 0 {
                    at_eof = true;
                    break;
                }
                buf.extend_from_slice(&scratch[..n]);
            }
            t_read += t_r.elapsed();
            let t_s = std::time::Instant::now();
            let span = fmt.scan_vblock(&buf, opts.vblock_bytes, at_eof)?;
            t_scan += t_s.elapsed();
            if span.bytes == 0 {
                if at_eof {
                    break;
                }
                // 巨记录（单条 > vblock_bytes）：缓冲已满仍无完整记录——强制再读一块
                // 保证进步（旧逻辑的每轮 64KB 追加天然满足，此处显式保留）。
                let n = reader.read(&mut scratch).map_err(GzError::Io)?;
                if n == 0 {
                    at_eof = true;
                } else {
                    buf.extend_from_slice(&scratch[..n]);
                }
                continue;
            }
            let t_c = std::time::Instant::now();
            let input = std::mem::take(&mut buf);
            let (input, rest) = input.split_at(span.bytes);
            let input = input.to_vec();
            buf = rest.to_vec();
            t_copy += t_c.elapsed();

            // 首块探测（在任何并行编码之前完成，保证确定性、无竞态）。
            // R6：只在**前缀子段**上探测（≤ PROBE_SAMPLE_BYTES，记录边界对齐）——探测
            // 成本从此与 vblock 尺寸解耦（旧行为 ∝ 块大小：vb16 首块全评估 3.1s，
            // 卡死大块策略）。同质数据上子段胜者 ≈ 全块胜者（probe-then-fix 实测体积代价
            // ≤0.016%）；子段取不到边界（巨记录）时回退全块。
            if opts.fast && winners.is_none() {
                let t_p = std::time::Instant::now();
                let probe_in: &[u8] = if input.len() > PROBE_SAMPLE_BYTES {
                    match fmt.scan_vblock(&input, PROBE_SAMPLE_BYTES, false) {
                        Ok(sp) if sp.bytes > 0 => &input[..sp.bytes],
                        _ => &input[..],
                    }
                } else {
                    &input[..]
                };
                winners = Some(probe_selectors(probe_in, None, fmt, opts)?);
                t_probe += t_p.elapsed();
            }

            // R7-2：明文 md5 与文件 xxh3 仍在主线程按序更新（md5 是顺序摘要，不能分块
            // 拼接），但**不再与编码串行**——编码已在后台线程，摘要与在途批次重叠。
            let t_h = std::time::Instant::now();
            file_hash.update(&input);
            content_md5.update(&input);
            t_hash += t_h.elapsed();
            stats.original_size += input.len() as u64;
            stats.record_count += span.records as u64;

            batch.push((vb_i, span.records as u32, input));
            vb_i += 1;
            if batch.len() >= window {
                dispatch!();
            }
            if at_eof && buf.is_empty() {
                break;
            }
        }
        // 尾巴（S1：收尾批次同样计入计时）。**没有在途批次时**（小文件：块数 ≤ 窗口，
        // 整个文件就是这一批）直接内联编码——省掉「为一批起一个线程」的投递/唤醒往返
        // （实测 mouse 4 块时该往返占 +7% wall）。
        if inflight.is_none() && !batch.is_empty() {
            let recs: Vec<(u32, u32)> = batch.iter().map(|(i, r, _)| (*i, *r)).collect();
            let t_w = std::time::Instant::now();
            let encoded = encode_batch(&batch, fmt, opts, winners.as_ref())?;
            write_encoded(&encoded, recs, &mut writer, &mut index, &mut out_pos, &mut stats)?;
            t_harvest += t_w.elapsed();
            batch.clear();
        } else {
            dispatch!();
            if let Some((recs, h)) = inflight.take() {
                let t_w = std::time::Instant::now();
                harvest_batch(h, recs, &mut writer, &mut index, &mut out_pos, &mut stats)?;
                t_harvest += t_w.elapsed();
            }
        }
        Ok(())
    });
    scope?;

    if timing {
        let wall = t_start.elapsed();
        let other = wall - t_scan - t_probe - t_harvest;
        eprintln!(
            "grz-timing: wall={:.2}s scan={:.2}s probe={:.2}s harvest(等并行编码+写)={:.2}s other={:.2}s \
             (read={:.2}s copy={:.2}s hash={:.2}s resid={:.2}s) window={window}",
            wall.as_secs_f64(),
            t_scan.as_secs_f64(),
            t_probe.as_secs_f64(),
            t_harvest.as_secs_f64(),
            other.as_secs_f64(),
            t_read.as_secs_f64(),
            t_copy.as_secs_f64(),
            t_hash.as_secs_f64(),
            (other - t_read - t_copy - t_hash).as_secs_f64(),
        );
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
    stats.content_md5 = content_md5.finalize().into();
    Ok(stats)
}

/// 一批 VBlock 的编码结果：每个 VBlock → (容器字节, vblock digest)。
type EncodedVBlocks = Vec<(Vec<u8>, u64)>;
/// 后台编码线程句柄。
type ScopedBatchHandle<'sc> = std::thread::ScopedJoinHandle<'sc, GzResult<EncodedVBlocks>>;
/// 在途批次：(VBlock 序号与记录数, 编码线程句柄)。序号/记录数用于 Footer 索引与统计。
type InFlightBatch<'sc> = (Vec<(u32, u32)>, ScopedBatchHandle<'sc>);

/// 并行编码一批 VBlock（在后台线程内跑，仍用同一个 rayon 全局池）。
/// rayon `collect` 保持输入顺序 → 输出确定性；返回顺序与 `batch` 一一对应。
fn encode_batch(
    batch: &[(u32, u32, Vec<u8>)],
    fmt: &dyn FormatCodec,
    opts: &CompressOptions,
    winners: Option<&HashMap<u8, (Codec, Compressor)>>,
) -> GzResult<Vec<(Vec<u8>, u64)>> {
    batch
        .par_iter()
        .map(|(i, recs, input)| encode_vblock(*i, *recs, input, fmt, opts, winners))
        .collect()
}

/// 按 FIFO 收割一批已编码结果：写出 + 记索引。
/// 写出顺序 = 批次顺序 = VBlock 顺序 → 与旧的同步 `flush_batch` 字节级一致。
fn harvest_batch<'sc, W: Write>(
    handle: ScopedBatchHandle<'sc>,
    recs: Vec<(u32, u32)>,
    writer: &mut W,
    index: &mut Vec<(u64, u64, u32, u64)>,
    out_pos: &mut u64,
    stats: &mut Stats,
) -> GzResult<()> {
    let encoded = handle
        .join()
        .map_err(|_| GzError::Codec("并行编码线程异常终止".into()))??;
    write_encoded(&encoded, recs, writer, index, out_pos, stats)
}

/// 写出一批编码结果并记索引（在途批次与内联收尾共用）。
fn write_encoded<W: Write>(
    encoded: &[(Vec<u8>, u64)],
    recs: Vec<(u32, u32)>,
    writer: &mut W,
    index: &mut Vec<(u64, u64, u32, u64)>,
    out_pos: &mut u64,
    stats: &mut Stats,
) -> GzResult<()> {
    // 显式长度断言：std/rayon prelude 都没有 `zip_eq`，而 zip 在长度不等时会静默截断
    // （截断 = 少写 VBlock / 索引缺项 = 容器损坏），故先断言再迭代。
    debug_assert_eq!(recs.len(), encoded.len(), "批次记录数与编码结果数不一致");
    if recs.len() != encoded.len() {
        return Err(GzError::Codec(format!(
            "内部错误：批次记录数 {} 与编码结果数 {} 不一致",
            recs.len(),
            encoded.len()
        )));
    }
    for ((_vb_i, num_records), (vb, digest)) in recs.into_iter().zip(encoded) {
        writer.write_all(vb)?;
        index.push((*out_pos, vb.len() as u64, num_records, *digest));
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
        // 流式解压 + 流式解析：避免"解压副本 + 全量解析"的额外 2× 峰值
        let zdec = zstd::stream::read::Decoder::new(std::io::Cursor::new(&blob))
            .map_err(|e| GzError::Codec(format!("内嵌参考解压初始化失败: {e}")))?;
        let r = std::sync::Arc::new(crate::reference::Reference::from_fasta_read(
            std::io::BufReader::with_capacity(1 << 20, zdec),
        )?);
        if r.digest() != ref_digest {
            return Err(GzError::Integrity { expected: ref_digest, actual: r.digest() });
        }
        Some(r)
    } else {
        if ref_present {
            let r = reference.as_ref().ok_or_else(|| {
                GzError::NeedsReference(
                    "该文件使用参考差分编码（ART/FASTQ-REF），解压需 --reference".into(),
                )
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
    let mut content_md5 = md5::Md5::new();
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
            content_md5.update(&chunk);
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
        content_md5.update(&pending);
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
    stats.content_md5 = content_md5.finalize().into();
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
    pub section_breakdown: Vec<(u8, &'static str, &'static str, u64, u64)>,
}

pub fn info(container: &[u8]) -> GzResult<FileMeta> {
    let parsed = parse_container(container)?;
    // 按 kind 聚合全部 VBlock 的段尺寸（recon/comp 求和，按 comp 降序）；
    // codec/compressor 取首次出现者作代表（grz 逐 VBlock 选型，可能不同）。
    use std::collections::BTreeMap;
    let mut agg: BTreeMap<u8, (&'static str, &'static str, u64, u64)> = BTreeMap::new();
    for vb in &parsed.vblocks {
        for s in &vb.sections {
            let e = agg
                .entry(s.meta.kind)
                .or_insert((codec_name(s.meta.codec), comp_name(s.meta.compressor), 0, 0));
            e.2 += s.meta.recon_len as u64;
            e.3 += s.meta.comp_len as u64;
        }
    }
    let mut breakdown: Vec<(u8, &'static str, &'static str, u64, u64)> = agg
        .into_iter()
        .map(|(k, (co, cp, r, c))| (k, co, cp, r, c))
        .collect();
    breakdown.sort_by(|a, b| b.4.cmp(&a.4));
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
    use crate::parse::{bam::Bam, fastq::Fastq, raw::Raw, sam::Sam, vcf::Vcf};
    match id {
        FORMAT_FASTQ => Ok(Box::new(Fastq)),
        FORMAT_SAM => Ok(Box::new(Sam)),
        FORMAT_BAM => Ok(Box::new(Bam)),
        FORMAT_VCF => Ok(Box::new(Vcf)),
        FORMAT_RAW => Ok(Box::new(Raw)),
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
            .ok_or_else(|| GzError::NeedsReference("参考差分编码需要参考基因组（-r）".into()))?;
        match id {
            FORMAT_BAM => Ok(Box::new(crate::parse::bam::BamWithRef::new(r))),
            FORMAT_SAM => Ok(Box::new(crate::parse::sam::SamWithRef::new(r))),
            FORMAT_FASTQ => Ok(Box::new(crate::parse::fastq::FastqWithRef::new(r))),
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
        FORMAT_RAW => "RAW",
        _ => "UNKNOWN",
    }
}

fn codec_name(id: u8) -> &'static str {
    match id {
        0 => "raw",
        1 => "delta",
        2 => "acgt2bit",
        3 => "fqz",
        4 => "monochar",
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
        5 => "lzma",
        6 => "bzip2",
        7 => "bsc",
        _ => "?",
    }
}

// ------------------------- 并行流式解压（并行解码 + 并行 gzip member） -------------------------

/// 线程局部 libdeflate 压缩器（含其内部工作区）与输出缓冲。
///
/// `libdeflater::Compressor::new` 会按 level 申请一块工作区（level 6 约 1MB）并在首次
/// 使用时缺页；输出解压成员切小（每 256KiB 一个）后，每次新建的分配/缺页成本会盖过
/// 压缩本身（实测 big_mouse 解压 CPU 31.8s→38.3s）。libdeflate 单次 `*_compress` 调用
/// 自包含、结果只取决于 (level, 输入字节)，因此跨成员复用不改变任何输出字节。
pub(crate) struct DeflateScratch {
    pub level: i32,
    pub c: libdeflater::Compressor,
    pub out: Vec<u8>,
}

thread_local! {
    pub(crate) static DEFLATE_SCRATCH: std::cell::RefCell<Option<DeflateScratch>> =
        const { std::cell::RefCell::new(None) };
}

/// 取（必要时按 level 重建）当前线程的压缩器 + 输出缓冲，在其上跑 `f`。
pub(crate) fn with_deflate_scratch<R, F>(level: i32, f: F) -> GzResult<R>
where
    F: FnOnce(&mut libdeflater::Compressor, &mut Vec<u8>) -> GzResult<R>,
{
    DEFLATE_SCRATCH.with(|cell| {
        let mut cell = cell.borrow_mut();
        if cell.as_ref().map_or(true, |d| d.level != level) {
            let lvl = libdeflater::CompressionLvl::new(level)
                .unwrap_or_else(|_| libdeflater::CompressionLvl::fastest());
            *cell = Some(DeflateScratch { level, c: libdeflater::Compressor::new(lvl), out: Vec::new() });
        }
        let d = cell.as_mut().unwrap();
        f(&mut d.c, &mut d.out)
    })
}

fn gzip_bytes(data: &[u8], level: u32) -> GzResult<Vec<u8>> {
    // libdeflate 的 gzip 压缩（标准 gzip 容器，gunzip/zcat/MultiGzDecoder 可读），
    // 比 flate2(miniz_oxide) 的 GzEncoder 快数倍，直接加速解压阶段的 gzip 重压缩。
    with_deflate_scratch(level.clamp(1, 12) as i32, |c, out| {
        let bound = c.gzip_compress_bound(data.len());
        if out.len() < bound {
            out.resize(bound, 0);
        }
        let n = c
            .gzip_compress(data, &mut out[..bound])
            .map_err(|e| GzError::Codec(format!("libdeflate gzip 压缩失败: {e:?}")))?;
        Ok(out[..n].to_vec())
    })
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

/// [`decompress_parallel`] 的输出形态。
///
/// - `Plain`：解码出的明文直接写出；
/// - `GzipMember`：每 VBlock 明文再切成 [`OUT_MEMBER_BYTES`] 小段，每段一个 gzip 成员
///   （multi-member gzip，段间并行）；
/// - `BgzfMember`：每 VBlock 明文独立压成 BGZF 成员流（无 EOF），主循环顺序拼接、
///   流尾追加单个 [`crate::parse::bam::BGZF_EOF`]——deflate 在解码 worker 内并行，
///   主循环只剩拷贝（R3：旧 BgzfWriter 串行 deflate 曾占 BAM 解压墙钟 ~90%）。
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum OutFlavor {
    Plain,
    GzipMember,
    BgzfMember,
}

/// 解码一个已读取压缩字节的 VBlock → 该块明文字节（含 section crc32 与 vblock digest 校验）。
/// 注：[`decompress_parallel`] 的计时版闭包内联了同构两步（sections → from_sections），
/// 此函数保留为串行语义参照。
#[allow(dead_code)]
fn decode_raw_vblock(raw: &RawVBlock, fmt: &dyn FormatCodec) -> GzResult<Vec<u8>> {
    let recon_sections = decode_raw_vblock_sections(raw)?;
    fmt.from_sections(&recon_sections)
}

/// 并行解压：顺序读取 VBlock 压缩字节 → rayon 并行解码（+ 并行输出成员）→ 写出线程按序摘要+落盘。
///
/// - [`OutFlavor::GzipMember`]：每 VBlock 明文按 [`OUT_MEMBER_BYTES`] 切段，每段独立压成
///   一个 gzip 成员，输出为 **multi-member gzip**（`gunzip`/`zcat`/`flate2::MultiGzDecoder`
///   可正常读取）。成员粒度与 VBlock 解耦后，gzip 重压缩并行度不再受块数限制
///   （旧行为：mouse 仅 4 成员 → 并行度 4，gzip 占其解压墙钟 ~43%）。
/// - [`OutFlavor::BgzfMember`]：每 VBlock 明文独立压成 BGZF 成员流（无 EOF），主循环
///   顺序拼接、流尾追加单个 EOF；deflate 并行在 worker 内（BAM 解压关键路径）。
/// - [`OutFlavor::Plain`]：并行解码后直接写出明文。
/// - 三级校验（section crc32、vblock xxh3、file xxh3）与串行 [`decompress_stream`] 完全一致，
///   输出明文字节级相同（含末尾换行按 `original_size` 裁剪）。
/// - 解码按 [`DECODE_WINDOW_MAX`] 有界窗口分批（读/解码/写出三段重叠），
///   明文 md5 与文件 xxh3 在专用写出线程按序计算（md5 为顺序摘要，不分块拼接）。
pub fn decompress_parallel<R: Read, W: Write + Send>(
    mut reader: R,
    mut writer: W,
    reference: Option<Arc<crate::reference::Reference>>,
    threads: usize,
    level: u32,
    flavor: OutFlavor,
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
        // 流式解压 + 流式解析：避免"解压副本 + 全量解析"的额外 2× 峰值
        let zdec = zstd::stream::read::Decoder::new(std::io::Cursor::new(&blob))
            .map_err(|e| GzError::Codec(format!("内嵌参考解压初始化失败: {e}")))?;
        let r = std::sync::Arc::new(crate::reference::Reference::from_fasta_read(
            std::io::BufReader::with_capacity(1 << 20, zdec),
        )?);
        if r.digest() != ref_digest {
            return Err(GzError::Integrity { expected: ref_digest, actual: r.digest() });
        }
        Some(r)
    } else {
        if ref_present {
            let r = reference.as_ref().ok_or_else(|| {
                GzError::NeedsReference(
                    "该文件使用参考差分编码，解压需 -r/--reference（或压缩时用 -R 内嵌打包）".into(),
                )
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
    // GRZ_TIMING 诊断：解压分相计时（dec=并行解码墙钟累计；sink=写出线程忙时；
    // sec/fmt/gz=跨块累计，非严格墙钟）。
    let timing = std::env::var_os("GRZ_TIMING").is_some();
    let t_start = std::time::Instant::now();
    let t_dec = std::sync::atomic::AtomicU64::new(0);
    let sink_busy = std::sync::atomic::AtomicU64::new(0);
    let t_read = std::sync::atomic::AtomicU64::new(0);
    let t_send = std::sync::atomic::AtomicU64::new(0);
    let a_sec = std::sync::atomic::AtomicU64::new(0);
    let a_fmt = std::sync::atomic::AtomicU64::new(0);
    let a_gz = std::sync::atomic::AtomicU64::new(0);

    // ---- 写出侧流水线（R7-2）----
    // 旧实现把「明文 md5 + 文件 xxh3 + write」放在主线程 flush_plain! 里串行做：
    // big_mouse 531MB 明文的 md5 ≈1.1s，占其解压墙钟（2.3s）近一半。md5 是顺序摘要、
    // 不能分块并行拼接，因此改为**两级专用线程按序消费**（md5 级 → 写盘+xxh3 级），
    // 与并行解码重叠；主循环只投递。通道有界（SINK_QUEUE 块）→ 在途明文受控。
    let inflight_max = decode_inflight(threads);
    let mut loop_out: GzResult<Decoded> = Err(GzError::InvalidFile("解压主循环未运行".into()));
    let mut md5_out: Option<GzResult<[u8; 16]>> = None;
    let mut sink_out: Option<GzResult<SinkOut>> = None;
    let sink_err: std::sync::Arc<std::sync::Mutex<Option<String>>> = Default::default();
    {
        let (tx, rx) = std::sync::mpsc::sync_channel::<ChunkOut>(SINK_QUEUE);
        let (tx2, rx2) = std::sync::mpsc::sync_channel::<ChunkOut>(SINK_QUEUE);
        std::thread::scope(|s| {
            let wr = s.spawn({
                let err2 = sink_err.clone();
                let busy = &sink_busy;
                move || {
                    let t0 = std::time::Instant::now();
                    let r =
                        write_stage(rx2, &mut writer, flavor == OutFlavor::BgzfMember, &err2);
                    if let Err(e) = &r {
                        *err2.lock().unwrap() = Some(e.to_string());
                    }
                    busy.store(t0.elapsed().as_nanos() as u64, std::sync::atomic::Ordering::Relaxed);
                    r
                }
            });
            let md = s.spawn({
                let err2 = sink_err.clone();
                move || {
                    let r = md5_stage(rx, tx2, &err2);
                    if let Err(e) = &r {
                        *err2.lock().unwrap() = Some(e.to_string());
                    }
                    r
                }
            });
            loop_out = decode_vblocks(
                &mut reader,
                &*fmt,
                flavor,
                level,
                inflight_max,
                &tx,
                &sink_err,
                &t_dec,
                &t_read,
                &t_send,
                &a_sec,
                &a_fmt,
                &a_gz,
            );
            drop(tx); // 末尾块已在 loop 内投递；此处只关闭通道
            md5_out = Some(md.join().unwrap_or_else(|_| {
                Err(GzError::Codec("解压 md5 线程异常终止".into()))
            }));
            // md5 级退出时其持有的转发 sender 已析构 → 写盘级收到 EOF
            sink_out = Some(wr.join().unwrap_or_else(|_| {
                Err(GzError::Codec("解压写盘线程异常终止".into()))
            }));
        });
    }
    let dec = loop_out?;
    let md5 = md5_out
        .take()
        .unwrap_or_else(|| Err(GzError::Codec("解压 md5 线程未启动".into())))?;
    let sink = sink_out
        .take()
        .unwrap_or_else(|| Err(GzError::Codec("解压写盘线程未启动".into())))?;

    if sink.written != dec.original_size {
        return Err(GzError::Integrity { expected: dec.original_size, actual: sink.written });
    }
    if dec.file_checksum != 0 && sink.file_hash != dec.file_checksum {
        return Err(GzError::Integrity { expected: dec.file_checksum, actual: sink.file_hash });
    }
    stats.original_size = dec.original_size;
    stats.vblocks = dec.vb_count;
    stats.record_count = dec.record_count;
    stats.file_checksum = dec.file_checksum;
    stats.content_md5 = md5;
    if timing {
        let f = |a: &std::sync::atomic::AtomicU64| -> f64 {
            a.load(std::sync::atomic::Ordering::Relaxed) as f64 / 1e9
        };
        eprintln!(
            "grz-dec-timing: wall={:.2}s read={:.2}s wait(等在途最老一个)={:.2}s send(等下游)={:.2}s \
             sink(异步 md5→写)={:.2}s inflight={inflight_max} member_kb={}\
             | sec={:.2}s fmt={:.2}s gz={:.2}s",
            t_start.elapsed().as_secs_f64(),
            f(&t_read),
            f(&t_dec),
            f(&t_send),
            f(&sink_busy),
            OUT_MEMBER_BYTES / 1024,
            f(&a_sec),
            f(&a_fmt),
            f(&a_gz),
        );
    }
    Ok(stats)
}

// ---------------- R7：解压输出成员分块 + 有界解码窗口 ----------------

/// [`OutFlavor::GzipMember`] 输出成员的目标明文大小（字节）。
///
/// 旧实现每 VBlock（默认 16MB）一个成员 → 中小文件成员数远小于线程数
/// （mouse 仅 4 个成员，gzip 重压缩并行度只有 4，实测占其解压墙钟 ~43%）。
/// 切成小成员后 gzip 在 rayon 上全核并行；输出仍是合法 multi-member gzip。
/// 取值见 `.work/route2/scan/scan.csv`：64 KiB / 256 KiB / 1 MiB 三档解压墙钟在噪声内
/// 同级，1 MiB 的还原体积最小（genozip 同数据还原体积的 88–92%）且 CPU 最低 → 取 1 MiB；
/// 解压输出 gzip 的 `--level` 保持默认 6（实测 level 1 会让还原体积越过
/// 「genozip ×1.05」上限：wgs 119%、atac 104%）。
const OUT_MEMBER_BYTES: usize = 1 << 20;

/// 在途 VBlock 解码任务上限：不再「攒满 threads 块才解码」（整文件明文驻留），
/// 也不再每批一个同步屏障；改为逐个派发、只等最老一个，使 读/解码/摘要+写 连续重叠。
/// 取值见 `.work/route2/`：16 在 big_mouse 上同时优于小窗口的并行度与大窗口的内存。
const DECODE_INFLIGHT_MAX: usize = 16;

/// 写出线程的在途块数（有界通道容量）。
const SINK_QUEUE: usize = 4;

fn decode_inflight(threads: usize) -> usize {
    threads.clamp(1, DECODE_INFLIGHT_MAX).max(2)
}

/// 解压写出侧「一个 VBlock 的成品」：明文（供顺序摘要）+ 要写出的字节。
/// `out` 为空表示直接写 `plain`（[`OutFlavor::Plain`]）。
struct ChunkOut {
    plain: Vec<u8>,
    out: Vec<Vec<u8>>,
}

/// 写出侧产物：写出字节数 + 明文流 xxh3（md5 由第一级单独返回）。
struct SinkOut {
    written: u64,
    file_hash: u64,
}

/// 解码主循环产物：Footer 关键字段 + 循环计数。
struct Decoded {
    original_size: u64,
    file_checksum: u64,
    vb_count: u64,
    record_count: u64,
}

/// 写出侧第一级：按序对明文做 MD5（顺序摘要，不能分块并行拼接），随后把块转发给写盘级。
/// 转发是所有权移动，不复制明文。
fn md5_stage(
    rx: std::sync::mpsc::Receiver<ChunkOut>,
    tx: std::sync::mpsc::SyncSender<ChunkOut>,
    err: &std::sync::Mutex<Option<String>>,
) -> GzResult<[u8; 16]> {
    use md5::Digest as _;
    let mut content_md5 = md5::Md5::new();
    while let Ok(ch) = rx.recv() {
        content_md5.update(&ch.plain);
        if tx.send(ch).is_err() {
            // 下游已退出：错误由其记录，这里只停止。
            break;
        }
    }
    let out = content_md5.finalize().into();
    let msg = err.lock().unwrap().clone();
    match msg {
        Some(m) => Err(GzError::Io(std::io::Error::other(m))),
        None => Ok(out),
    }
}

/// 写出侧第二级：按序落盘 + 明文流 xxh3。
/// 摘要/校验语义与旧主线程 `flush_plain!` 逐字节一致（同一顺序、同一输入）。
/// `bgzf_eof`：BAM 输出在所有成员之后追加单个 BGZF EOF 块（不计入明文字节数，
/// 与旧实现同一位置）。
fn write_stage<W: Write>(
    rx: std::sync::mpsc::Receiver<ChunkOut>,
    w: &mut W,
    bgzf_eof: bool,
    err: &std::sync::Mutex<Option<String>>,
) -> GzResult<SinkOut> {
    // 落盘失败必须**先记录真实文案再返回**：主循环（emit_chunk → sink_dead）与 md5 级
    // 都会立刻读取该共享槽，晚于返回就会退化成泛化文案。
    let fail = |e: GzError| -> GzError {
        *err.lock().unwrap() = Some(e.to_string());
        e
    };
    let mut file_hash = Xxh3::new();
    let mut written = 0u64;
    while let Ok(ch) = rx.recv() {
        file_hash.update(&ch.plain);
        let r = if ch.out.is_empty() {
            w.write_all(&ch.plain).map_err(GzError::Io)
        } else {
            let mut r = Ok(());
            for m in &ch.out {
                if let Err(e) = w.write_all(m).map_err(GzError::Io) {
                    r = Err(e);
                    break;
                }
            }
            r
        };
        if let Err(e) = r {
            return Err(fail(e));
        }
        written += ch.plain.len() as u64;
    }
    if bgzf_eof {
        if let Err(e) = w.write_all(crate::parse::bam::BGZF_EOF).map_err(GzError::Io) {
            return Err(fail(e));
        }
    }
    if let Err(e) = w.flush().map_err(GzError::Io) {
        return Err(fail(e));
    }
    // 上游级（md5）若已失败，其文案已在槽中：如实上浮，不掩盖。
    let msg = err.lock().unwrap().clone();
    match msg {
        Some(m) => Err(GzError::Io(std::io::Error::other(m))),
        None => Ok(SinkOut { written, file_hash: file_hash.digest() }),
    }
}

/// 生成一个明文的输出成员集合。
///
/// - [`OutFlavor::GzipMember`]：按 [`OUT_MEMBER_BYTES`] 切块，**每块一个 gzip 成员**，
///   块间用 rayon 并行（嵌套在 VBlock 级 map 内，靠 work-stealing 补足小文件的并行度）；
/// - [`OutFlavor::BgzfMember`]：BGZF 成员流（内部已按 64KiB 分块，见 bam::bgzf_members）；
/// - [`OutFlavor::Plain`]：无成员，写出线程直接写明文。
fn out_members(flavor: OutFlavor, plain: &[u8], level: u32) -> GzResult<Vec<Vec<u8>>> {
    match flavor {
        OutFlavor::GzipMember => {
            if plain.is_empty() {
                return Ok(vec![gzip_bytes(plain, level)?]);
            }
            plain.par_chunks(OUT_MEMBER_BYTES).map(|c| gzip_bytes(c, level)).collect()
        }
        OutFlavor::BgzfMember => Ok(vec![crate::parse::bam::bgzf_members(plain)?]),
        OutFlavor::Plain => Ok(Vec::new()),
    }
}

/// 写出投递状态：末尾 VBlock 暂存（末尾换行要按 `original_size` 裁剪，故不能提前写出）
/// + 已投递明文字节数（裁剪判据，与旧 `written` 同义）。
#[derive(Default)]
struct SinkState {
    pending_tail: Option<ChunkOut>,
    sent_total: u64,
}

/// 投递一个 VBlock 成品：先把它暂存，再把上一块（此时已确定不是全局末尾）送入通道。
fn emit_chunk(
    ch: ChunkOut,
    sink: &mut SinkState,
    tx: &std::sync::mpsc::SyncSender<ChunkOut>,
    sink_err: &std::sync::Mutex<Option<String>>,
    t_send: &std::sync::atomic::AtomicU64,
) -> GzResult<()> {
    if let Some(prev) = sink.pending_tail.replace(ch) {
        sink.sent_total += prev.plain.len() as u64;
        let t0 = std::time::Instant::now();
        let r = tx.send(prev).map_err(|_| sink_dead(sink_err));
        t_send.fetch_add(t0.elapsed().as_nanos() as u64, std::sync::atomic::Ordering::Relaxed);
        r?;
    }
    Ok(())
}

/// 写出线程已退出（写失败/校验失败）：把它记录的真实错误带回主循环。
fn sink_dead(sink_err: &std::sync::Mutex<Option<String>>) -> GzError {
    let msg = sink_err.lock().unwrap().clone().unwrap_or_else(|| "解压写出线程已退出".into());
    GzError::Io(std::io::Error::other(msg))
}

/// 解码一个 VBlock：section 并行解码（[`decode_raw_vblock_sections`]）+ `from_sections`
/// 重组 + 输出成员分块并行（[`out_members`]）。三层都在同一个 rayon 池内靠
/// work-stealing 协调（无嵌套线程池，不会过订阅）。
fn decode_one(
    rb: &RawVBlock,
    fmt: &dyn FormatCodec,
    flavor: OutFlavor,
    level: u32,
    a_sec: &std::sync::atomic::AtomicU64,
    a_fmt: &std::sync::atomic::AtomicU64,
    a_gz: &std::sync::atomic::AtomicU64,
) -> GzResult<ChunkOut> {
    let add = |a: &std::sync::atomic::AtomicU64, d: std::time::Duration| {
        a.fetch_add(d.as_nanos() as u64, std::sync::atomic::Ordering::Relaxed);
    };
    let s0 = std::time::Instant::now();
    let sections = decode_raw_vblock_sections(rb)?;
    let s1 = std::time::Instant::now();
    let plain = fmt.from_sections(&sections)?;
    let s2 = std::time::Instant::now();
    let out = out_members(flavor, &plain, level)?;
    add(a_sec, s1.saturating_duration_since(s0));
    add(a_fmt, s2.saturating_duration_since(s1));
    add(a_gz, s2.elapsed());
    Ok(ChunkOut { plain, out })
}

/// 并行解码主循环：顺序读取 VBlock 压缩字节 → **逐个**派发解码任务（在途上限
/// [`DECODE_INFLIGHT_MAX`]）→ 只等待最老的一个并按序投递给写出线程。
///
/// 旧实现按 `batch.len() >= threads` 攒批：① 整文件明文一次性驻留（big_mouse 531MB）；
/// ② 每批一个同步屏障，写出线程要等整批改完才开始摘要，md5/写无法与解码重叠。
/// 改为「在途窗口 + 只等最老一个」后：读、解码、摘要+写 三段连续重叠，且输出顺序
/// 仍严格等于 VBlock 顺序。末尾换行裁剪语义不变：最后一块明文暂存到 Footer 读到
/// `original_size` 后再裁剪投递。
#[allow(clippy::too_many_arguments)]
fn decode_vblocks<R: Read>(
    reader: &mut R,
    fmt: &dyn FormatCodec,
    flavor: OutFlavor,
    level: u32,
    inflight_max: usize,
    tx: &std::sync::mpsc::SyncSender<ChunkOut>,
    sink_err: &std::sync::Mutex<Option<String>>,
    t_dec: &std::sync::atomic::AtomicU64,
    t_read: &std::sync::atomic::AtomicU64,
    t_send: &std::sync::atomic::AtomicU64,
    a_sec: &std::sync::atomic::AtomicU64,
    a_fmt: &std::sync::atomic::AtomicU64,
    a_gz: &std::sync::atomic::AtomicU64,
) -> GzResult<Decoded> {
    let mut sink = SinkState::default();
    let mut vb_count = 0u64;
    let mut record_count = 0u64;
    let mut footer = Decoded { original_size: 0, file_checksum: 0, vb_count: 0, record_count: 0 };

    // 注：rayon::scope 的 spawn 不返回句柄（无法「只等最老一个」），故用
    // std::thread::scope：每个 VBlock 一个宿主线程，其内部并行（section / 输出成员）
    // 仍走同一个 rayon 全局池——宿主线程只是投递与等待，不构成额外线程池。
    std::thread::scope(|s| -> GzResult<()> {
        let mut inflight: std::collections::VecDeque<(
            u64,
            std::thread::ScopedJoinHandle<'_, GzResult<ChunkOut>>,
        )> = std::collections::VecDeque::new();
        // 收割最老的一个在途任务（唯一的阻塞点），按序投递。
        macro_rules! join_oldest {
            () => {
                if let Some((nrec, h)) = inflight.pop_front() {
                    record_count += nrec;
                    let t0 = std::time::Instant::now();
                    let ch = h
                        .join()
                        .map_err(|_| GzError::Codec("并行解码线程异常终止".into()))??;
                    t_dec.fetch_add(
                        t0.elapsed().as_nanos() as u64,
                        std::sync::atomic::Ordering::Relaxed,
                    );
                    emit_chunk(ch, &mut sink, tx, sink_err, t_send)?;
                }
            };
        }

        loop {
            let tr0 = std::time::Instant::now();
            let tag = read_exact(reader, 4)?;
            if tag == FT_MAGIC {
                break;
            }
            if tag != VB_MAGIC {
                return Err(GzError::InvalidFile("VBlock/Footer 魔数错误".into()));
            }
            let _vblock_i = rd_u32(reader)?;
            let num_records = rd_u32(reader)?;
            let digest = rd_u64(reader)?;
            let section_count = rd_u16(reader)? as usize;
            let mut sections = Vec::with_capacity(section_count);
            for _ in 0..section_count {
                let kind = read_exact(reader, 1)?[0];
                let codec_id = read_exact(reader, 1)?[0];
                let comp_id = read_exact(reader, 1)?[0];
                let recon_len = rd_u32(reader)?;
                let comp_len = rd_u32(reader)?;
                let crc = rd_u32(reader)?;
                let payload = read_exact(reader, comp_len as usize)?;
                sections.push(RawSection { kind, codec_id, comp_id, recon_len, crc, payload });
            }
            let rb = RawVBlock { num_records, digest, sections };
            t_read.fetch_add(tr0.elapsed().as_nanos() as u64, std::sync::atomic::Ordering::Relaxed);
            vb_count += 1;
            inflight.push_back((
                num_records as u64,
                s.spawn(move || decode_one(&rb, fmt, flavor, level, a_sec, a_fmt, a_gz)),
            ));
            if inflight.len() > inflight_max {
                join_oldest!();
            }
        }

        // ---- Footer ----
        let vblock_count = rd_u32(reader)? as usize;
        let original_size = rd_u64(reader)?;
        let _record_count = rd_u64(reader)?;
        let file_checksum = rd_u64(reader)?;
        let checksum_algo = read_exact(reader, 1)?[0];
        let on_len = rd_u16(reader)? as usize;
        let orig_name = read_exact(reader, on_len)?;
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
            let off = rd_u64(reader)?;
            let cl = rd_u64(reader)?;
            let nr = rd_u32(reader)?;
            let dg = rd_u64(reader)?;
            foot_cover.extend_from_slice(&off.to_le_bytes());
            foot_cover.extend_from_slice(&cl.to_le_bytes());
            foot_cover.extend_from_slice(&nr.to_le_bytes());
            foot_cover.extend_from_slice(&dg.to_le_bytes());
        }
        let footer_crc = rd_u32(reader)?;
        if crc32(&foot_cover) != footer_crc {
            return Err(GzError::Checksum {
                location: "footer".into(),
                expected: footer_crc,
                actual: crc32(&foot_cover),
            });
        }

        // 剩余在途任务按序收尾
        while !inflight.is_empty() {
            join_oldest!();
        }

        // 最后一个 VBlock：按 original_size 裁剪末尾多余换行，再投递。
        if let Some(mut ch) = sink.pending_tail.take() {
            let mut trimmed = false;
            while (sink.sent_total + ch.plain.len() as u64) > original_size {
                if ch.plain.last() == Some(&b'\n') {
                    ch.plain.pop();
                    trimmed = true;
                } else {
                    break;
                }
            }
            if trimmed {
                // 明文变短 → 输出成员需重算（仅全局末尾块；触发时通常只裁 0–1 字节）
                ch.out = out_members(flavor, &ch.plain, level)?;
            }
            {
                let t0 = std::time::Instant::now();
                let r = tx.send(ch).map_err(|_| sink_dead(sink_err));
                t_send.fetch_add(t0.elapsed().as_nanos() as u64, std::sync::atomic::Ordering::Relaxed);
                r?;
            }
        }

        footer = Decoded { original_size, file_checksum, vb_count, record_count };
        Ok(())
    })?;

    Ok(footer)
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
    // 统一走同步双流实现（联合编码）；内存版仅是缓冲包装
    let mut buf = std::io::Cursor::new(Vec::new());
    let stats = compress_paired_stream(r1, r2, &mut buf, fmt, opts, name1, name2)?;
    writer.write_all(&buf.into_inner())?;
    writer.flush()?;
    Ok(stats)
}

/// 从 FASTQ 流读取 `want` 条记录（4 行/条）追加到 `out`，返回实际读取的记录数。
/// 块始终落在记录边界上；R1/R2 用同一记录数切块即可天然一一对应。
fn read_fq_records<R: BufRead>(reader: &mut R, want: usize, out: &mut Vec<u8>) -> GzResult<usize> {
    let mut lines = 0usize;
    let mut line = Vec::new();
    for _ in 0..want * 4 {
        line.clear();
        let n = reader.read_until(b'\n', &mut line).map_err(GzError::Io)?;
        if n == 0 {
            break; // EOF
        }
        out.extend_from_slice(&line);
        lines += 1;
    }
    Ok(lines / 4)
}

/// paired 批量编码的单块产物：`(R1 VBlock, R1 摘要, R2 VBlock, R2 摘要)`。
type PairedEncodedVb = (Vec<u8>, u64, Vec<u8>, u64);

/// 编码一个 R2 VBlock（联合编码：`mate` 是配对的 R1 块明文，作为编码上下文）。
/// 与 [`encode_vblock`] 的唯一差别是 section 经由 `to_sections_paired` 产出。
fn encode_vblock_paired(
    vblock_i: u32,
    num_records: u32,
    input: &[u8],
    mate: &[u8],
    fmt: &dyn FormatCodec,
    opts: &CompressOptions,
    winners: Option<&HashMap<u8, (Codec, Compressor)>>,
) -> GzResult<(Vec<u8>, u64)> {
    let sections = fmt.to_sections_paired(input, mate)?;
    let mut digest_in = Vec::new();
    let mut body = Vec::new();
    for sec in &sections {
        let (codec, comp, payload) =
            compress_section_candidates(&sec.data, sec.kind, &opts.strategy, winners, opts.level, opts.best)?;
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

/// paired 流式压缩（同步双流版）：R1/R2 两个输入按**相同记录数**逐块推进，
/// R2 的每个 VBlock 在编码时引用 R1 对应块的明文（双端联合编码：名字引用 + 序列重叠），
/// R1 侧与单流压缩完全一致。
///
/// 布局与旧版一致：外层 `GRNZP` + 两个完整子容器（grz1 在前）。为让 grz1 区段先完成，
/// R2 的 VBlock（压缩后）暂存在内存缓冲里，随后按序写出——内存峰值额外增加
/// 约 R2 子容器的压缩体大小（通常远小于其明文）。
///
/// 块对齐规则：每块记录数由 `vblock_bytes` 估算（约 350B/记录），R2 精确读同样条数，
/// 保证 R1/R2 块一一对应；任一侧提前 EOF 或条数不符即报错。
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
    let created_by = format!("genozip-rs {}", env!("CARGO_PKG_VERSION"));

    // ---- 外层 meta（与旧版一致） ----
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

    let mut br1 = BufReader::with_capacity(1 << 20, r1);
    let mut br2 = BufReader::with_capacity(1 << 20, r2);

    // ---- 子容器 header（R1/R2 各一个；paired 不使用参考） ----
    let build_header = |fmt: &dyn FormatCodec| -> Vec<u8> {
        let mut h = Vec::new();
        h.extend_from_slice(MAGIC);
        put_u16(&mut h, FORMAT_VERSION);
        h.push(fmt.format_id());
        put_u16(&mut h, 0u16); // flags
        put_u32(&mut h, opts.vblock_bytes as u32);
        put_u16(&mut h, CODEC_VERSION);
        h.push(0u8); // ref_present
        put_u64(&mut h, 0u64); // ref_digest
        h.push(0u8); // embed_ref
        put_u64(&mut h, 0u64); // ref_blob len
        put_u16(&mut h, created_by.len() as u16);
        h.extend_from_slice(created_by.as_bytes());
        let hc = crc32(&h);
        put_u32(&mut h, hc);
        h
    };
    let hdr1 = build_header(fmt);
    let hdr2 = build_header(fmt);
    w.write_all(&hdr1)?;
    let mut out_pos1 = hdr1.len() as u64;

    // ---- 同步逐块压缩（批量并行编码：块间独立，rayon 并行；collect 保序 → 输出确定） ----
    let threads = if opts.threads == 0 { rayon::current_num_threads() } else { opts.threads.max(1) };
    let want = (opts.vblock_bytes / 350).clamp(64, 4096); // 每块记录数估算
    let mut stats1 = Stats::default();
    let mut stats2 = Stats::default();
    let mut index1: Vec<(u64, u64, u32, u64)> = Vec::new();
    let mut index2: Vec<(u64, u64, u32, u64)> = Vec::new();
    let mut buf2: Vec<u8> = Vec::new(); // R2 VBlock（压缩后）缓冲
    let mut file_hash1 = Xxh3::new();
    let mut file_hash2 = Xxh3::new();
    let mut cm5_1 = md5::Md5::new();
    let mut cm5_2 = md5::Md5::new();
    let mut vb1_count = 0u64;
    let mut vb2_count = 0u64;
    let mut vb2_region = hdr2.len() as u64; // index2 的 offset 基准（子容器内绝对位置）

    // 批量缓冲：(blk1, blk2, 记录数)。读是顺序的，编码是并行的。
    let mut batch: Vec<(Vec<u8>, Vec<u8>, usize)> = Vec::new();
    let mut eof = false;
    // probe-then-fix 选择器：R1/R2 各自首块探测出的 kind→胜者压缩器（只读）。
    let mut winners1: Option<HashMap<u8, (Codec, Compressor)>> = None;
    let mut winners2: Option<HashMap<u8, (Codec, Compressor)>> = None;

    loop {
        if !eof {
            let mut blk1 = Vec::new();
            let n1 = read_fq_records(&mut br1, want, &mut blk1)?;
            if n1 == 0 {
                eof = true;
            } else {
                let mut blk2 = Vec::new();
                let n2 = read_fq_records(&mut br2, n1, &mut blk2)?;
                if n2 != n1 {
                    return Err(GzError::InvalidFile(format!(
                        "paired 两端记录数不一致: R1 {n1} vs R2 {n2}"
                    )));
                }
                if n1 < want {
                    eof = true; // 读不满一块 → 已到文件尾
                }
                // 首块探测（在并行 flush 之前，保证确定性、无竞态）
                if opts.fast && winners1.is_none() {
                    winners1 = Some(probe_selectors(&blk1, None, fmt, opts)?);
                    winners2 = Some(probe_selectors(&blk2, Some(&blk1), fmt, opts)?);
                }
                batch.push((blk1, blk2, n1));
            }
        }
        if batch.len() >= threads || (eof && !batch.is_empty()) {
            let base1 = vb1_count;
            let base2 = vb2_count;
            let n_batch = batch.len();
            let w1 = winners1.as_ref();
            let w2 = winners2.as_ref();
            let encoded: GzResult<Vec<PairedEncodedVb>> = batch
                .par_iter()
                .enumerate()
                .map(|(i, (b1, b2, n))| {
                    let (vb1, d1) =
                        encode_vblock((base1 + i as u64) as u32, *n as u32, b1, fmt, opts, w1)?;
                    let (vb2, d2) = encode_vblock_paired(
                        (base2 + i as u64) as u32, *n as u32, b2, b1, fmt, opts, w2,
                    )?;
                    Ok((vb1, d1, vb2, d2))
                })
                .collect();
            let encoded = encoded?;
            for ((b1, b2, n), (vb1, d1, vb2, d2)) in batch.drain(..).zip(encoded) {
                file_hash1.update(&b1);
                cm5_1.update(&b1);
                stats1.original_size += b1.len() as u64;
                stats1.record_count += n as u64;
                w.write_all(&vb1)?;
                index1.push((out_pos1, vb1.len() as u64, n as u32, d1));
                out_pos1 += vb1.len() as u64;

                file_hash2.update(&b2);
                cm5_2.update(&b2);
                stats2.original_size += b2.len() as u64;
                stats2.record_count += n as u64;
                index2.push((vb2_region, vb2.len() as u64, n as u32, d2));
                vb2_region += vb2.len() as u64;
                buf2.extend_from_slice(&vb2);
            }
            vb1_count += n_batch as u64;
            vb2_count += n_batch as u64;
        }
        if eof && batch.is_empty() {
            break;
        }
    }

    // ---- grz1 footer ----
    let mut foot1 = Vec::new();
    foot1.extend_from_slice(FT_MAGIC);
    put_u32(&mut foot1, vb1_count as u32);
    put_u64(&mut foot1, stats1.original_size);
    put_u64(&mut foot1, stats1.record_count);
    put_u64(&mut foot1, file_hash1.digest());
    foot1.push(1u8); // checksum algo: xxh3
    put_u16(&mut foot1, name1.len() as u16);
    foot1.extend_from_slice(name1.as_bytes());
    for (offset, comp_len, records, digest) in &index1 {
        put_u64(&mut foot1, *offset);
        put_u64(&mut foot1, *comp_len);
        put_u32(&mut foot1, *records);
        put_u64(&mut foot1, *digest);
    }
    let fc1 = crc32(&foot1[4..]);
    put_u32(&mut foot1, fc1);
    w.write_all(&foot1)?;

    // ---- grz2 子容器：header + 缓冲的 VBlock + footer ----
    w.write_all(&hdr2)?;
    w.write_all(&buf2)?;
    let mut foot2 = Vec::new();
    foot2.extend_from_slice(FT_MAGIC);
    put_u32(&mut foot2, vb2_count as u32);
    put_u64(&mut foot2, stats2.original_size);
    put_u64(&mut foot2, stats2.record_count);
    put_u64(&mut foot2, file_hash2.digest());
    foot2.push(1u8);
    put_u16(&mut foot2, name2.len() as u16);
    foot2.extend_from_slice(name2.as_bytes());
    for (offset, comp_len, records, digest) in &index2 {
        put_u64(&mut foot2, *offset);
        put_u64(&mut foot2, *comp_len);
        put_u32(&mut foot2, *records);
        put_u64(&mut foot2, *digest);
    }
    let fc2 = crc32(&foot2[4..]);
    put_u32(&mut foot2, fc2);
    w.write_all(&foot2)?;
    w.flush()?;

    // ---- 回填 len1/len2/crc（与旧版一致） ----
    let len1 = out_pos1 + foot1.len() as u64; // 含 hdr1 起点
    let len2 = hdr2.len() as u64 + buf2.len() as u64 + foot2.len() as u64;
    w.seek(SeekFrom::Start(len1_off))?;
    w.write_all(&len1.to_le_bytes())?;
    w.write_all(&len2.to_le_bytes())?;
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

    stats1.vblocks = vb1_count;
    stats2.vblocks = vb2_count;
    stats1.file_checksum = file_hash1.digest();
    stats2.file_checksum = file_hash2.digest();
    stats1.content_md5 = cm5_1.finalize().into();
    stats2.content_md5 = cm5_2.finalize().into();
    stats1.compressed_size = len1;
    stats2.compressed_size = len2;
    Ok(PairedStats {
        meta: PairedMeta { name1: name1.to_string(), name2: name2.to_string() },
        r1: stats1,
        r2: stats2,
    })
}

/// 从流中读取下一个 VBlock 的压缩字节（含各 section 的 crc/digest 校验所需元数据）；
/// 遇到 Footer 魔数返回 `None`。是 [`decode_raw_vblock`] 的取数端。
fn read_next_vblock<R: Read>(reader: &mut R) -> GzResult<Option<RawVBlock>> {
    let tag = read_exact(reader, 4)?;
    if tag == FT_MAGIC {
        return Ok(None);
    }
    if tag != VB_MAGIC {
        return Err(GzError::InvalidFile("VBlock/Footer 魔数错误".into()));
    }
    let _vblock_i = rd_u32(reader)?;
    let num_records = rd_u32(reader)?;
    let digest = rd_u64(reader)?;
    let section_count = rd_u16(reader)? as usize;
    let mut sections = Vec::with_capacity(section_count);
    for _ in 0..section_count {
        let kind = read_exact(reader, 1)?[0];
        let codec_id = read_exact(reader, 1)?[0];
        let comp_id = read_exact(reader, 1)?[0];
        let recon_len = rd_u32(reader)?;
        let comp_len = rd_u32(reader)?;
        let crc = rd_u32(reader)?;
        let payload = read_exact(reader, comp_len as usize)?;
        sections.push(RawSection { kind, codec_id, comp_id, recon_len, crc, payload });
    }
    Ok(Some(RawVBlock { num_records, digest, sections }))
}

/// 读取并校验子容器 Footer，返回 `(original_size, record_count, file_checksum)`。
fn read_and_verify_footer<R: Read>(reader: &mut R, expect_vb_count: u64) -> GzResult<(u64, u64, u64)> {
    let vblock_count = rd_u32(reader)? as u64;
    if vblock_count != expect_vb_count {
        return Err(GzError::InvalidFile(format!(
            "Footer VBlock 数 {vblock_count} != 实际 {expect_vb_count}"
        )));
    }
    let original_size = rd_u64(reader)?;
    let record_count = rd_u64(reader)?;
    let file_checksum = rd_u64(reader)?;
    let checksum_algo = read_exact(reader, 1)?[0];
    let on_len = rd_u16(reader)? as usize;
    let orig_name = read_exact(reader, on_len)?;
    let mut foot_cover = Vec::new();
    foot_cover.extend_from_slice(&(vblock_count as u32).to_le_bytes());
    foot_cover.extend_from_slice(&original_size.to_le_bytes());
    foot_cover.extend_from_slice(&record_count.to_le_bytes());
    foot_cover.extend_from_slice(&file_checksum.to_le_bytes());
    foot_cover.push(checksum_algo);
    foot_cover.extend_from_slice(&(on_len as u16).to_le_bytes());
    foot_cover.extend_from_slice(&orig_name);
    for _ in 0..vblock_count {
        let off = rd_u64(reader)?;
        let cl = rd_u64(reader)?;
        let nr = rd_u32(reader)?;
        let dg = rd_u64(reader)?;
        foot_cover.extend_from_slice(&off.to_le_bytes());
        foot_cover.extend_from_slice(&cl.to_le_bytes());
        foot_cover.extend_from_slice(&nr.to_le_bytes());
        foot_cover.extend_from_slice(&dg.to_le_bytes());
    }
    let footer_crc = rd_u32(reader)?;
    if crc32(&foot_cover) != footer_crc {
        return Err(GzError::Checksum {
            location: "footer".into(),
            expected: footer_crc,
            actual: crc32(&foot_cover),
        });
    }
    Ok((original_size, record_count, file_checksum))
}

/// 把 VBlock 压缩字节解码为 section 明文（crc + codec + xxh3 三级校验），
/// 不做格式级重组——由调用方选择普通或 paired 的 `from_sections`。
fn decode_raw_vblock_sections(raw: &RawVBlock) -> GzResult<Vec<SectionData>> {
    // R6 配套：块内 section 并行解码（section 相互独立，collect 保序；rayon 嵌套
    // ——块级外层 map + section 级内层——靠 work-stealing 安全）。动机：vblock 恒
    // 16MB 后块数少（并行度 = min(块数, threads)），块内串行 section 成为中小文件
    // 解压墙钟主导（mouse 3 块时实测解压 +128.6% vs gz）。
    let decoded: Vec<GzResult<(u8, Vec<u8>)>> = raw
        .sections
        .par_iter()
        .map(|s| {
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
            Ok((s.kind, recon))
        })
        .collect();
    let mut recon_sections = Vec::with_capacity(raw.sections.len());
    let mut digest_in = Vec::new();
    for d in decoded {
        let (kind, recon) = d?;
        digest_in.extend_from_slice(&recon);
        recon_sections.push(SectionData { kind, data: recon });
    }
    if xxh3(&digest_in) != raw.digest {
        return Err(GzError::Integrity { expected: raw.digest, actual: xxh3(&digest_in) });
    }
    Ok(recon_sections)
}

/// 并行 gzip 写出**一侧**的明文块：除最后一块（留作 pending 供末尾裁剪）外，
/// 其余块用 rayon 并行 gzip 后按流顺序写出。md5 对 gzip 前的明文按流顺序累计。
fn flush_side<W: Write>(
    w: &mut W,
    pending: &mut Option<Vec<u8>>,
    new_plains: &mut Vec<Vec<u8>>,
    gzip_out: bool,
    level: u32,
    hasher: &mut md5::Md5,
) -> GzResult<()> {
    let mut all: Vec<Vec<u8>> = Vec::with_capacity(new_plains.len() + 1);
    if let Some(p) = pending.take() {
        all.push(p);
    }
    all.append(new_plains);
    if all.is_empty() {
        return Ok(());
    }
    if all.len() == 1 {
        // 仅一块：留作 pending（可能是末尾块，需按 original_size 裁剪）
        *pending = all.pop();
        return Ok(());
    }
    let last = all.pop().unwrap(); // 留出作 pending
    for p in &all {
        hasher.update(p);
    }
    if gzip_out {
        let gz: Vec<GzResult<Vec<u8>>> =
            all.par_iter().map(|p| gzip_bytes(p, level)).collect();
        for g in gz {
            w.write_all(&g?)?;
        }
    } else {
        for p in &all {
            w.write_all(p)?;
        }
    }
    *pending = Some(last);
    Ok(())
}

/// paired 同步交错解压：R1/R2 两个子容器流按 VBlock 一一配对解码，
/// R2 侧的联合编码段（名字引用 R1 / 序列重叠）以 R1 对应块明文为窗口还原；
/// 旧格式段自动走独立解码，与旧 paired 文件兼容。
///
/// 输出明文按各侧 Footer 的 `original_size` 裁剪尾部换行（最后一块暂存到 Footer 读完）。
/// `gzip_out=true` 时两侧明文各自压缩为 multi-member gzip 后写出。
pub fn decompress_paired_sync<R1: Read, R2: Read, W1: Write, W2: Write>(
    mut r1: R1,
    mut r2: R2,
    mut w1: W1,
    mut w2: W2,
    gzip_out: bool,
    level: u32,
) -> GzResult<(Stats, Stats)> {
    // paired 仅 FASTQ；两个子容器 header 各自校验（paired 不使用参考）
    let h1 = read_header(&mut r1)?;
    let _h2 = read_header(&mut r2)?;
    let _ = (&h1.ref_present, &h1.embed_ref);
    let fmt = Fastq;

    let mut stats1 = Stats::default();
    let mut stats2 = Stats::default();
    let mut pending1: Option<Vec<u8>> = None;
    let mut pending2: Option<Vec<u8>> = None;
    let mut md5_1 = md5::Md5::new();
    let mut md5_2 = md5::Md5::new();
    let mut vb1_count = 0u64;
    let mut vb2_count = 0u64;
    let threads = rayon::current_num_threads().max(1);

    // 批量并行解码：R1/R2 各自并行；R2 的联合段用**同索引** R1 块明文作 mate 窗口。
    // 新格式两端块一一对应（压缩端保证记录数一致），故按索引配对安全。
    let mut batch1: Vec<RawVBlock> = Vec::new();
    let mut batch2: Vec<RawVBlock> = Vec::new();
    let mut eof1 = false;
    let mut eof2 = false;

    loop {
        if !eof1 {
            match read_next_vblock(&mut r1)? {
                Some(vb) => batch1.push(vb),
                None => eof1 = true,
            }
        }
        if !eof2 {
            match read_next_vblock(&mut r2)? {
                Some(vb) => batch2.push(vb),
                None => eof2 = true,
            }
        }
        let drained = batch1.len() >= threads || batch2.len() >= threads
            || ((eof1 || eof2) && (!batch1.is_empty() || !batch2.is_empty()));
        if !drained {
            if eof1 && eof2 {
                break;
            }
            continue;
        }
        if batch1.is_empty() && batch2.is_empty() {
            break;
        }

        let n1 = batch1.len();
        let n2 = batch2.len();
        let n = n1.min(n2);

        // 并行解码 R1
        let plain1: Vec<GzResult<Vec<u8>>> = batch1[..n]
            .par_iter()
            .map(|vb| {
                let sections = decode_raw_vblock_sections(vb)?;
                fmt.from_sections(&sections)
            })
            .collect();
        // 并行解码 R2（联合段用同索引 R1 明文）
        let plain2: Vec<GzResult<Vec<u8>>> = batch2[..n]
            .par_iter()
            .enumerate()
            .map(|(idx, vb)| {
                let sections = decode_raw_vblock_sections(vb)?;
                let mate_ref = sections.iter().any(|s| {
                    (s.kind == crate::parse::fq_section::QNAME
                        && s.data.first() == Some(&crate::parse::fastq::fq_paired_qname::MATE_REF))
                        || (s.kind == crate::parse::fq_section::SEQ
                            && s.data.first() == Some(&crate::parse::fastq::fq_paired_seq::FLAG))
                });
                if mate_ref {
                    match plain1.get(idx).and_then(|r| r.as_ref().ok()) {
                        Some(m) => fmt.from_sections_paired(&sections, m),
                        None => Err(GzError::InvalidFile(
                            "paired 联合解码缺少对应 R1 块（文件可能损坏或两端块数不一致）".into(),
                        )),
                    }
                } else {
                    fmt.from_sections(&sections)
                }
            })
            .collect();

        // 收集本批明文（主批 + 余量），统一交给 flush_side 并行 gzip 写出
        let mut plains1: Vec<Vec<u8>> = Vec::with_capacity(n);
        let mut plains2: Vec<Vec<u8>> = Vec::with_capacity(n);
        let mut it1 = plain1.into_iter();
        let mut it2 = plain2.into_iter();
        for i in 0..n {
            let p1 = it1.next().expect("plain1 数量不足")?;
            stats1.record_count += batch1[i].num_records as u64;
            stats1.original_size += p1.len() as u64;
            plains1.push(p1);
            vb1_count += 1;

            let p2 = it2.next().expect("plain2 数量不足")?;
            stats2.record_count += batch2[i].num_records as u64;
            stats2.original_size += p2.len() as u64;
            plains2.push(p2);
            vb2_count += 1;
        }
        batch1.drain(..n);
        batch2.drain(..n);

        // 余量（两端块数不等时）：独立解码
        while !batch1.is_empty() {
            let vb = batch1.remove(0);
            let sections = decode_raw_vblock_sections(&vb)?;
            let p = fmt.from_sections(&sections)?;
            stats1.record_count += vb.num_records as u64;
            stats1.original_size += p.len() as u64;
            plains1.push(p);
            vb1_count += 1;
        }
        while !batch2.is_empty() {
            let vb = batch2.remove(0);
            let sections = decode_raw_vblock_sections(&vb)?;
            let p = fmt.from_sections(&sections)?;
            stats2.record_count += vb.num_records as u64;
            stats2.original_size += p.len() as u64;
            plains2.push(p);
            vb2_count += 1;
        }

        flush_side(&mut w1, &mut pending1, &mut plains1, gzip_out, level, &mut md5_1)?;
        flush_side(&mut w2, &mut pending2, &mut plains2, gzip_out, level, &mut md5_2)?;

        if eof1 && eof2 && batch1.is_empty() && batch2.is_empty() {
            break;
        }
    }

    // ---- 两个 Footer 校验 + 最后一块裁剪写出 ----
    let (os1, _rc1, _fc1) = read_and_verify_footer(&mut r1, vb1_count)?;
    let (os2, _rc2, _fc2) = read_and_verify_footer(&mut r2, vb2_count)?;

    let trim_to = |plain: &mut Vec<u8>, target: u64, written_before: u64| -> bool {
        let mut changed = false;
        while written_before + plain.len() as u64 > target {
            if plain.last() == Some(&b'\n') {
                plain.pop();
                changed = true;
            } else {
                break;
            }
        }
        changed
    };

    let mut written1 = stats1.original_size - pending1.as_ref().map_or(0, |p| p.len() as u64);
    if let Some(p) = pending1.as_mut() {
        trim_to(p, os1, written1);
        written1 += p.len() as u64;
        md5_1.update(p.as_slice());
        let out = if gzip_out { gzip_bytes(p, level)? } else { std::mem::take(p) };
        w1.write_all(&out)?;
    }
    let mut written2 = stats2.original_size - pending2.as_ref().map_or(0, |p| p.len() as u64);
    if let Some(p) = pending2.as_mut() {
        trim_to(p, os2, written2);
        written2 += p.len() as u64;
        md5_2.update(p.as_slice());
        let out = if gzip_out { gzip_bytes(p, level)? } else { std::mem::take(p) };
        w2.write_all(&out)?;
    }

    if written1 != os1 {
        return Err(GzError::Integrity { expected: os1, actual: written1 });
    }
    if written2 != os2 {
        return Err(GzError::Integrity { expected: os2, actual: written2 });
    }
    stats1.vblocks = vb1_count;
    stats2.vblocks = vb2_count;
    stats1.content_md5 = md5_1.finalize().into();
    stats2.content_md5 = md5_2.finalize().into();
    Ok((stats1, stats2))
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

#[cfg(test)]
mod tests {
    use super::*;
    use crate::parse::fastq::Fastq;
    use crate::synth;
    use flate2::read::MultiGzDecoder;
    use std::io::Read;

    /// R7：`encode_vblock` 用流式 XXH3 取代「先连接全部 section 再摘要」。
    /// 二者必须逐位相同，否则 VBlock digest / Footer 索引会变（= .grz 字节变化）。
    #[test]
    fn xxh3_streaming_equals_concatenation() {
        let mut data: Vec<u8> = Vec::new();
        let mut x = 0x9E37_79B9_7F4A_7C15u64;
        for _ in 0..200_000 {
            x = x.wrapping_mul(636_413_622_384_679_3005).wrapping_add(1442695040888963407);
            data.extend_from_slice(&x.to_le_bytes());
        }
        // 任意切块顺序都应与一次性摘要一致（section 边界不影响）
        for chunk in [1usize, 7, 63, 64, 65, 1000, 65_536] {
            let mut h = Xxh3::new();
            for part in data.chunks(chunk) {
                h.update(part);
            }
            assert_eq!(h.digest(), xxh3(&data), "chunk={chunk}");
        }
    }

    /// R7：gzip 输出成员按 OUT_MEMBER_BYTES 切分——成员数 = ceil(len/块)，
    /// 每段独立可解，拼接后仍是合法 multi-member gzip 且解回原明文。
    #[test]
    fn gzip_out_members_are_independent_chunks() {
        let plain: Vec<u8> = (0..(OUT_MEMBER_BYTES * 2 + 1234)).map(|i| (i % 251) as u8).collect();
        let members = out_members(OutFlavor::GzipMember, &plain, 6).unwrap();
        assert_eq!(members.len(), 3, "成员数应为 ceil(len/1MiB)");
        // 每个成员都以 gzip 魔数开头
        for m in &members {
            assert_eq!(&m[..2], &[0x1f, 0x8b], "成员缺少 gzip 头");
        }
        // 单成员各自可解
        for (i, m) in members.iter().enumerate() {
            let mut back = Vec::new();
            MultiGzDecoder::new(&m[..]).read_to_end(&mut back).unwrap();
            assert_eq!(back, plain[i * OUT_MEMBER_BYTES..][..back.len()]);
        }
        // 拼接整体可解
        let mut back = Vec::new();
        let mut cat: Vec<u8> = Vec::new();
        for m in &members {
            cat.extend_from_slice(m);
        }
        MultiGzDecoder::new(&cat[..]).read_to_end(&mut back).unwrap();
        assert_eq!(back, plain);
    }

    /// R7：Plain / BgzfMember 两种形态的成员语义（Plain 无成员；BGZF 单流）。
    #[test]
    fn out_members_flavor_shapes() {
        let plain = b"ACGT".repeat(1000);
        assert!(out_members(OutFlavor::Plain, &plain, 6).unwrap().is_empty());
        let bgzf = out_members(OutFlavor::BgzfMember, &plain, 6).unwrap();
        assert_eq!(bgzf.len(), 1, "BGZF 成员流按 VBlock 交付一个整体");
        // 空明文：仍产出一个成员（与旧实现一致，避免写出 0 成员的 gzip 流）
        assert_eq!(out_members(OutFlavor::GzipMember, &[], 6).unwrap().len(), 1);
    }

    /// R7：压缩侧有界窗口 + 在途批次 FIFO 收割——不同 threads（= 不同窗口）
    /// 必须产出逐字节相同的 .grz。
    #[test]
    fn compress_is_identical_across_window_sizes() {
        let raw = synth::synth_fastq(20_000, 90, 71);
        let mut ref_out: Option<Vec<u8>> = None;
        for threads in [1usize, 2, 3, 8, 16] {
            let o = CompressOptions {
                vblock_bytes: 4096,
                strategy: crate::compress::Strategy::Auto,
                level: 6,
                threads,
                checksum: true,
                reference: None,
                embed_reference: false,
                fast: true,
                best: false,
            };
            let c = compress(&raw, &Fastq, &o).unwrap();
            match &ref_out {
                Some(r) => assert_eq!(&c, r, "threads={threads} 输出与 threads=1 不一致"),
                None => ref_out = Some(c),
            }
        }
        let c = ref_out.unwrap();
        let back = decompress(&c).unwrap();
        assert_eq!(back, raw);
    }

    /// R7：解压侧「在途窗口 + 只等最老一个」的输出必须与串行一致，
    /// 且跨 threads（含窗口边界）稳定。
    #[test]
    fn decompress_pipeline_matches_serial_across_threads() {
        let raw = synth::synth_fastq(30_000, 90, 72);
        let o = CompressOptions {
            vblock_bytes: 8192,
            strategy: crate::compress::Strategy::Auto,
            level: 6,
            threads: 4,
            checksum: true,
            reference: None,
            embed_reference: false,
            fast: true,
            best: false,
        };
        let c = compress(&raw, &Fastq, &o).unwrap();
        let serial = decompress(&c).unwrap();
        assert_eq!(serial, raw);
        for t in [1usize, 2, 3, 5, 8, 32] {
            let mut out = Vec::new();
            let st =
                decompress_parallel(&c[..], &mut out, None, t, 6, OutFlavor::GzipMember).unwrap();
            let mut back = Vec::new();
            MultiGzDecoder::new(&out[..]).read_to_end(&mut back).unwrap();
            assert_eq!(back, raw, "threads={t} 解压还原明文不一致");
            assert_eq!(st.content_md5, serial_md5(&raw), "threads={t} 内容 md5 不一致");
        }
    }

    /// 写出线程错误回传：输出写入失败必须作为错误浮出（旧实现是主线程 write_all 直接返回）。
    #[test]
    fn decompress_reports_write_error() {
        let raw = synth::synth_fastq(6000, 80, 73);
        let o = CompressOptions {
            vblock_bytes: 4096,
            strategy: crate::compress::Strategy::Auto,
            level: 6,
            threads: 4,
            checksum: true,
            reference: None,
            embed_reference: false,
            fast: true,
            best: false,
        };
        let c = compress(&raw, &Fastq, &o).unwrap();
        let mut w = FailingWriter { after: 16, written: 0 };
        let r = decompress_parallel(&c[..], &mut w, None, 4, 6, OutFlavor::Plain);
        match r {
            Ok(_) => panic!("写盘失败应返回错误"),
            Err(e) => {
                // 必须是写盘线程的原始文案（而非「解压写出线程已退出」这类泛化降级）
                let s = e.to_string();
                assert!(s.contains("ENOSPC(sim)"), "应回传写盘失败的真实错误文案，实际: {s}");
            }
        }
    }

    /// 只在前 `after` 字节后开始失败的 writer（模拟 ENOSPC）。
    struct FailingWriter {
        after: usize,
        written: usize,
    }
    impl Write for FailingWriter {
        fn write(&mut self, buf: &[u8]) -> std::io::Result<usize> {
            if self.written >= self.after {
                return Err(std::io::Error::new(std::io::ErrorKind::Other, "ENOSPC(sim)"));
            }
            self.written += buf.len();
            Ok(buf.len())
        }
        fn flush(&mut self) -> std::io::Result<()> {
            Ok(())
        }
    }

    /// 同上，但走「多成员」写出分支（`ch.out` 非空 → 逐成员 write_all）。
    #[test]
    fn decompress_reports_write_error_multimember() {
        let raw = synth::synth_fastq(6000, 80, 74);
        let o = CompressOptions {
            vblock_bytes: 4096,
            strategy: crate::compress::Strategy::Auto,
            level: 6,
            threads: 4,
            checksum: true,
            reference: None,
            embed_reference: false,
            fast: true,
            best: false,
        };
        let c = compress(&raw, &Fastq, &o).unwrap();
        let mut w = FailingWriter { after: 8, written: 0 };
        let r = decompress_parallel(&c[..], &mut w, None, 4, 6, OutFlavor::GzipMember);
        match r {
            Ok(_) => panic!("写盘失败应返回错误"),
            Err(e) => {
                let s = e.to_string();
                assert!(s.contains("ENOSPC(sim)"), "多成员分支应回传写盘失败的真实文案，实际: {s}");
            }
        }
    }

    fn serial_md5(raw: &[u8]) -> [u8; 16] {
        use md5::Digest as _;
        let mut m = md5::Md5::new();
        m.update(raw);
        m.finalize().into()
    }
}
