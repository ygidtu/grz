//! 格式解析层：把文本/二进制格式解析成“记录”，并做**列式转置**（每个字段一个 section）。
//!
//! 这是 genozip 的核心思想之一：不按“行/记录”整体压缩，而按“字段/列”分组压缩，
//! 让同类型数据相邻，从而显著提升压缩率。同时支持**流式**：`scan_vblock` 在记录边界处
//! 切出一个 VBlock，使压缩器无需把整个文件读入内存。
pub mod bam;
pub mod fastq;
pub mod raw;
pub mod sam;
pub mod vcf;

use crate::error::{GzError, GzResult};
use crate::varint;

/// 一个“段”的转置结果：该字段在本 VBlock 内所有记录的自定界字节流。
#[derive(Debug, Clone)]
pub struct SectionData {
    pub kind: u8,
    pub data: Vec<u8>,
}

/// `scan_vblock` 的返回：一个 VBlock 覆盖的字节数与其中的记录数。
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct VblockSpan {
    pub bytes: usize,
    pub records: usize,
}

/// 各格式统一的解析/转置/切块接口。实现此 trait 即可接入新的生物信息学格式。
pub trait FormatCodec: Send + Sync {
    /// 格式 id（写入容器头）。
    fn format_id(&self) -> u8;
    /// 人类可读名。
    fn name(&self) -> &'static str;

    /// 从 `buf`（起始于记录边界）扫描出一个 VBlock：返回覆盖字节数（<= `max_bytes`，
    /// 至少含一个完整记录；若不足一个完整记录则 `bytes=0` 表示需要更多输入）。
    /// `final_chunk=true` 表示输入已到末尾：此时允许把无结尾换行的最后一条记录计入。
    fn scan_vblock(&self, buf: &[u8], max_bytes: usize, final_chunk: bool) -> GzResult<VblockSpan>;

    /// 把一个 VBlock 的字节转置成若干 section。
    fn to_sections(&self, raw: &[u8]) -> GzResult<Vec<SectionData>>;
    /// 由 section 还原该 VBlock 的字节（要求与输入字节一致）。
    #[expect(clippy::wrong_self_convention, reason = "FormatCodec 的多态方法需要 &self")]
    fn from_sections(&self, sections: &[SectionData]) -> GzResult<Vec<u8>>;

    /// paired 变体：`mate_raw` 是配对子容器中**对应 VBlock 的明文**（记录数与本块一致、
    /// 按顺序一一对应），编码时可引用它消除双端冗余（R2 序列与 R1 重叠、名字相同）。
    /// 默认实现忽略 mate，行为与 [`FormatCodec::to_sections`] 一致。
    fn to_sections_paired(&self, raw: &[u8], mate_raw: &[u8]) -> GzResult<Vec<SectionData>> {
        let _ = mate_raw;
        self.to_sections(raw)
    }
    /// paired 变体的还原端。默认实现忽略 mate。
    #[expect(clippy::wrong_self_convention, reason = "FormatCodec 的多态方法需要 &self")]
    fn from_sections_paired(&self, sections: &[SectionData], mate_raw: &[u8]) -> GzResult<Vec<u8>> {
        let _ = mate_raw;
        self.from_sections(sections)
    }
}

/// 段类型（FASTQ）。不同格式在各自模块定义自己的段集合。
pub mod fq_section {
    pub const QNAME_LEN: u8 = 1;
    pub const QNAME: u8 = 2;
    pub const SEQ_LEN: u8 = 3; // FASTQ 中 SEQ 与 QUAL 等长，共用一个长度列
    pub const SEQ: u8 = 4;
    pub const QUAL: u8 = 5;
}

/// 把一组字段值打包成自定界字节流：`varint(count) ++ varint(len_i)* ++ 拼接数据`。
/// 用于列式转置，保证可无损还原。
pub fn pack_columns(items: &[&[u8]]) -> Vec<u8> {
    let total: usize = items.iter().map(|i| i.len()).sum();
    let mut out = Vec::with_capacity(total + items.len() * 2 + 4);
    varint::write_varint(&mut out, items.len() as u64);
    for it in items {
        varint::write_varint(&mut out, it.len() as u64);
    }
    for it in items {
        out.extend_from_slice(it);
    }
    out
}

/// 解包 [`pack_columns`]。
pub fn unpack_columns(buf: &[u8]) -> GzResult<Vec<Vec<u8>>> {
    let mut pos = 0usize;
    let count = varint::read_varint(buf, &mut pos)? as usize;
    let mut lens = Vec::with_capacity(count.min(1 << 20));
    for _ in 0..count {
        lens.push(varint::read_varint(buf, &mut pos)? as usize);
    }
    let mut out = Vec::with_capacity(count);
    for (i, &l) in lens.iter().enumerate() {
        if pos + l > buf.len() {
            return Err(GzError::InvalidFile(format!("列数据越界（第 {i} 项, 需 {l} 字节）")));
        }
        out.push(buf[pos..pos + l].to_vec());
        pos += l;
    }
    Ok(out)
}

/// [`unpack_columns`] 的扁平版：返回 (偏移表, 借用 buf 的数据段)，**零逐项分配**。
/// 行拼装类路径（VCF 解压）每列数万项，逐项 `to_vec` 会造成分配风暴——
/// 实测 VCF 解压 RSS 随并发 worker 线性涨（~19.5MB/线程，32t 时 655MB）。
/// 偏移用 u32：单列数据 ≤ 一个 VBlock（≤64MB），足够。
pub fn unpack_columns_flat<'a>(buf: &'a [u8]) -> GzResult<(Vec<u32>, &'a [u8])> {
    let mut pos = 0usize;
    let count = varint::read_varint(buf, &mut pos)? as usize;
    let mut off: Vec<u32> = Vec::with_capacity(count + 1);
    off.push(0u32);
    for i in 0..count {
        let l = varint::read_varint(buf, &mut pos)? as usize;
        let last = off[i];
        let next = u32::try_from(l)
            .ok()
            .and_then(|x| last.checked_add(x))
            .ok_or_else(|| GzError::InvalidFile(format!("列数据越界（第 {i} 项, 需 {l} 字节）")))?;
        off.push(next);
    }
    let end = pos + off[count] as usize;
    if end > buf.len() {
        return Err(GzError::InvalidFile(format!("列数据越界（共需 {} 字节）", end - pos)));
    }
    Ok((off, &buf[pos..end]))
}

/// 扫描文本格式（FASTQ/SAM/VCF）中按 `\n` 分隔的记录边界，切出一个 VBlock。
///
/// - 至少返回一个完整行；若 `buf` 中不足一个完整行则返回 0。
/// - 头部行（`#`/`@`/`##`）作为普通行计入首个 VBlock。
pub fn scan_text_vblock(buf: &[u8], max_bytes: usize, final_chunk: bool) -> VblockSpan {
    let mut bytes = 0usize;
    let mut records = 0usize;
    let mut i = 0usize;
    while i < buf.len() {
        if buf[i] == b'\n' {
            let line_end = i + 1;
            if records > 0 && line_end > max_bytes {
                break;
            }
            bytes = line_end;
            records += 1;
        }
        i += 1;
        // 缓冲用尽且块未满、非末尾 → 需要更多输入。
        // 否则会把每次 read 到的 64KB 当成一个 VBlock（历史 bug：--vblock-mb 形同虚设，
        // LZMA 等大上下文压缩器只拿到 64KB 窗口，比率损失严重）。
        if i == buf.len() && !final_chunk && bytes < max_bytes {
            return VblockSpan { bytes: 0, records: 0 };
        }
    }
    // 末尾无换行的残行：仅在 final_chunk 时计入（否则等待更多输入）。
    if final_chunk && bytes < buf.len() && (records == 0 || bytes <= max_bytes) {
        bytes = buf.len();
        records += 1;
    }
    VblockSpan { bytes, records }
}

/// FASTQ 专用：按 **4 行一条记录** 的边界切块（不能用单行边界，否则会切断记录）。
pub fn scan_fastq_vblock(buf: &[u8], max_bytes: usize, final_chunk: bool) -> VblockSpan {
    let mut bytes = 0usize;
    let mut records = 0usize;
    let mut i = 0usize;
    loop {
        let mut lines = 0usize;
        let mut complete = true;
        for _ in 0..4 {
            match buf[i..].iter().position(|&b| b == b'\n') {
                Some(p) => {
                    i += p + 1;
                    lines += 1;
                }
                None => {
                    if final_chunk && i < buf.len() {
                        i = buf.len();
                        lines += 1;
                    } else {
                        // 行未完成（缓冲末尾无换行）→ 需要更多输入。
                        // 否则会把每次 read 到的 64KB 当成一个 VBlock（历史 bug）。
                        if !final_chunk {
                            return VblockSpan { bytes: 0, records: 0 };
                        }
                        complete = false;
                        break;
                    }
                }
            }
        }
        if !complete || lines < 4 {
            break;
        }
        // 块满 → 在记录边界收尾
        if records > 0 && i > max_bytes {
            break;
        }
        // 缓冲用尽且块未满、非末尾 → 需要更多输入（同上：避免 64KB 小 VBlock）
        if i >= buf.len() && !final_chunk {
            return VblockSpan { bytes: 0, records: 0 };
        }
        bytes = i;
        records += 1;
        if i >= buf.len() {
            break;
        }
    }
    VblockSpan { bytes, records }
}

/// 按前缀字节切分“头部块 / 记录块”。`is_header_line` 判断某行是否属于头部。
/// 返回 `(header_bytes, rest_bytes)`，header 含其结尾换行。
pub fn split_header_prefix(raw: &[u8], is_header_line: fn(&[u8]) -> bool) -> (&[u8], &[u8]) {
    let mut pos = 0usize;
    while pos < raw.len() {
        let nl = match raw[pos..].iter().position(|&b| b == b'\n') {
            Some(p) => pos + p + 1,
            None => raw.len(),
        };
        let line = &raw[pos..nl.min(raw.len())];
        let line_body = if line.last() == Some(&b'\n') { &line[..line.len() - 1] } else { line };
        if is_header_line(line_body) {
            pos = nl;
        } else {
            break;
        }
    }
    (&raw[..pos], &raw[pos..])
}

/// 按 `\n` 切分为行（去掉因末尾换行产生的空尾元素）。
pub fn split_lines(rest: &[u8]) -> Vec<&[u8]> {
    let mut v: Vec<&[u8]> = rest.split(|&b| b == b'\n').collect();
    if v.last() == Some(&&b""[..]) {
        v.pop();
    }
    v
}

/// 把字节流按换行边界切成若干段（每段约 `block` 字节，段尾含换行；最后一段可能无换行）。
/// 返回 `(start, end)` 字节区间，用于并行解析（保证每段是完整行）。
pub fn split_at_newlines(raw: &[u8], block: usize) -> Vec<(usize, usize)> {
    let block = block.max(1);
    let mut ranges = Vec::new();
    let mut cur_start = 0usize;
    let mut i = 0usize;
    while i < raw.len() {
        if raw[i] == b'\n' {
            i += 1;
            if i - cur_start >= block {
                ranges.push((cur_start, i));
                cur_start = i;
            }
            continue;
        }
        i += 1;
    }
    if cur_start < raw.len() {
        ranges.push((cur_start, raw.len()));
    }
    if ranges.is_empty() && !raw.is_empty() {
        ranges.push((0, raw.len()));
    }
    ranges
}

#[cfg(test)]
mod scan_fix_tests {
    use super::*;

    #[test]
    fn scan_4mb_vblock_produces_4mb_span() {
        // 13000 条 ORF 风格 reads（336B/条 ≈ 4.4MB），vblock_bytes = 4MB
        let mut data = Vec::new();
        for i in 0..13000 {
            data.extend_from_slice(
                format!("@E250222804L1C001R0020000{i:04}/1\n{}\n+\n{}\n",
                        "ACGT".repeat(38), "!".repeat(152)).as_bytes(),
            );
        }
        let max_bytes = 4 * 1024 * 1024;
        let span = scan_fastq_vblock(&data, max_bytes, false);
        println!("span.bytes={} span.records={} data.len={}", span.bytes, span.records, data.len());
        assert!(
            span.bytes > 3 * 1024 * 1024,
            "VBlock 应接近 4MB，实际 {} 字节 —— scan 在缓冲区末尾提前截断",
            span.bytes
        );
    }
}
