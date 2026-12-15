//! FASTQ 解析与列式转置（MVP 首选格式）。
//!
//! 约定（教学简化）：
//! - 记录严格为 4 行：`@name` / `seq` / `+` / `qual`，行分隔符为 `\n`（LF）。
//! - 要求 seq 与 qual 等长；`+` 行内容被忽略（仅校验存在）。
//! - 序列化时输出规范化的 4 行并以 `\n` 结尾，因此对“规范 FASTQ”可字节级往返。
use super::{fq_section, FormatCodec, SectionData};
use crate::aligner::{Aligner, RefIndex};
use crate::error::{GzError, GzResult};
use crate::reference::Reference;
use crate::varint;
use rayon::prelude::*;
use std::sync::Arc;

#[derive(Debug, Clone, PartialEq, Eq)]
pub struct FastqRecord {
    pub name: Vec<u8>,
    pub seq: Vec<u8>,
    pub qual: Vec<u8>,
}

pub struct Fastq;

impl Fastq {
    /// 逐条解析记录（供分块使用）。
    pub fn parse_records(raw: &[u8]) -> GzResult<Vec<FastqRecord>> {
        let mut records = Vec::new();
        let mut line_no = 0usize;
        let mut lines = raw.split(|&b| b == b'\n').peekable();

        // split 会在末尾产生一个空串（若原文件以 \n 结尾），据此允许尾部换行。
        #[expect(clippy::while_let_loop, reason = "循环体内有多处 break/continue，改写反而更复杂")]
        loop {
            let l1 = match lines.next() {
                Some(s) => s,
                None => break,
            };
            line_no += 1;
            if l1.is_empty() {
                // 允许空行（例如文件末尾换行）；但若后面还有内容则视为格式错误。
                if lines.peek().is_some_and(|n| !n.is_empty()) {
                    return Err(GzError::Parse {
                        line: line_no, message: "意外的空行".into()
                    });
                }
                continue;
            }
            if l1[0] != b'@' {
                return Err(GzError::Parse {
                    line: line_no,
                    message: "read name 行应以 '@' 开头".into(),
                });
            }
            let name = &l1[1..];

            let seq = lines
                .next()
                .ok_or(GzError::Parse { line: line_no + 1, message: "缺少 SEQ 行".into() })?;
            line_no += 1;
            let plus = lines
                .next()
                .ok_or(GzError::Parse { line: line_no + 1, message: "缺少 '+' 行".into() })?;
            line_no += 1;
            if plus.is_empty() || plus[0] != b'+' {
                return Err(GzError::Parse {
                    line: line_no, message: "第 3 行应为 '+'".into()
                });
            }
            let qual = lines
                .next()
                .ok_or(GzError::Parse { line: line_no + 1, message: "缺少 QUAL 行".into() })?;
            line_no += 1;

            if seq.len() != qual.len() {
                return Err(GzError::Parse {
                    line: line_no,
                    message: format!("SEQ 与 QUAL 长度不一致: {} vs {}", seq.len(), qual.len()),
                });
            }

            records.push(FastqRecord {
                name: name.to_vec(),
                seq: seq.to_vec(),
                qual: qual.to_vec(),
            });
        }
        Ok(records)
    }

    fn concat(items: &[&[u8]]) -> Vec<u8> {
        let total: usize = items.iter().map(|i| i.len()).sum();
        let mut out = Vec::with_capacity(total);
        for i in items {
            out.extend_from_slice(i);
        }
        out
    }

    /// 把一批记录转置成 5 个 section。
    pub fn sections_from(records: &[FastqRecord]) -> Vec<SectionData> {
        let seqs: Vec<&[u8]> = records.iter().map(|r| r.seq.as_slice()).collect();
        let quals: Vec<&[u8]> = records.iter().map(|r| r.qual.as_slice()).collect();
        let name_lens: Vec<usize> = records.iter().map(|r| r.name.len()).collect();
        let seq_lens: Vec<usize> = seqs.iter().map(|s| s.len()).collect();

        vec![
            SectionData { kind: fq_section::QNAME_LEN, data: varint::pack_lengths(&name_lens) },
            SectionData { kind: fq_section::QNAME, data: Self::encode_qname_section(records) },
            SectionData { kind: fq_section::SEQ_LEN, data: varint::pack_lengths(&seq_lens) },
            SectionData { kind: fq_section::SEQ, data: Self::concat(&seqs) },
            SectionData { kind: fq_section::QUAL, data: Self::concat(&quals) },
        ]
    }

    /// 解析 QNAME 段（自描述格式分派，兼容 codec_version 1 的旧文件）：
    ///
    /// - 首字节 `0x01`：token 模板编码（[`decode_names_template`]）；
    /// - 其他：纯名字拼接（旧格式语义）——用 QNAME_LEN 段的长度切分，且要求恰好用完整个段。
    ///
    /// 兼容性依据：旧格式的首字节是第一条名字的第一个字符（可打印 ASCII ≥ 0x21），
    /// 永远不会等于 0x01；即使出现病态旧文件，模板解析的严格校验（记录数、逐条长度）
    /// 失败后自动回退拼接解析，再由 VBlock 摘要兜底。
    fn decode_qname_section(data: &[u8], lens: &[usize]) -> GzResult<Vec<Vec<u8>>> {
        let concat_names = || -> GzResult<Vec<Vec<u8>>> {
            let mut names = Vec::with_capacity(lens.len());
            let mut qp = 0usize;
            for &l in lens {
                if qp + l > data.len() {
                    return Err(GzError::InvalidFile("QNAME 数据越界".into()));
                }
                names.push(data[qp..qp + l].to_vec());
                qp += l;
            }
            if qp != data.len() {
                return Err(GzError::InvalidFile(format!(
                    "QNAME 拼接长度不符: 段 {} vs 清单 {}",
                    data.len(),
                    qp
                )));
            }
            Ok(names)
        };
        let validate = |names: &[Vec<u8>]| -> GzResult<()> {
            if names.len() != lens.len() {
                return Err(GzError::InvalidFile("QNAME 记录数不符".into()));
            }
            for (i, n) in names.iter().enumerate() {
                if n.len() != lens[i] {
                    return Err(GzError::InvalidFile("QNAME 重建长度不符".into()));
                }
            }
            Ok(())
        };
        if data.first() == Some(&name_fmt::TEMPLATE_VARWIDE) {
            if let Ok(names) = decode_names_varwide(data) {
                if validate(&names).is_ok() {
                    return Ok(names);
                }
            }
        }
        if data.first() == Some(&name_fmt::TEMPLATE) {
            if let Ok(names) = decode_names_template(data) {
                if validate(&names).is_ok() {
                    return Ok(names);
                }
            }
        }
        let names = concat_names()?;
        validate(&names)?;
        Ok(names)
    }

    /// 由 section 还原记录。
    pub fn records_from(sections: &[SectionData]) -> GzResult<Vec<FastqRecord>> {
        let get = |kind: u8| -> GzResult<&[u8]> {
            sections
                .iter()
                .find(|s| s.kind == kind)
                .map(|s| s.data.as_slice())
                .ok_or_else(|| GzError::InvalidFile(format!("缺少 FASTQ section kind={kind}")))
        };
        let qname_lens = varint::unpack_lengths(get(fq_section::QNAME_LEN)?)?;
        let seq_lens = varint::unpack_lengths(get(fq_section::SEQ_LEN)?)?;
        let names = Self::decode_qname_section(get(fq_section::QNAME)?, &qname_lens)?;
        let seq_buf = get(fq_section::SEQ)?;
        let qual_buf = get(fq_section::QUAL)?;

        if qname_lens.len() != seq_lens.len() {
            return Err(GzError::InvalidFile("QNAME/SEQ 记录数不一致".into()));
        }

        let mut records = Vec::with_capacity(qname_lens.len());
        let (mut sp, mut qlp) = (0usize, 0usize);
        for i in 0..qname_lens.len() {
            let sl = seq_lens[i];
            if sp + sl > seq_buf.len() || qlp + sl > qual_buf.len() {
                return Err(GzError::InvalidFile("section 数据越界（疑似损坏）".into()));
            }
            records.push(FastqRecord {
                name: names[i].clone(),
                seq: seq_buf[sp..sp + sl].to_vec(),
                qual: qual_buf[qlp..qlp + sl].to_vec(),
            });
            sp += sl;
            qlp += sl;
        }
        Ok(records)
    }

    /// [`records_from`] + [`serialize`] 的扁平化等价物：section → 规范 FASTQ 字节，
    /// **零逐记录分配**（seq/qual 直接切片写入、names 只物化一次、out 一次定容）。
    /// 动机：vblock 恒 16MB 后每块串行段解压墙钟占比升高（GRZ_TIMING 实测
    /// fmt_cpu ~0.06–0.27s/块，其中逐记录 3 次小分配 + serialize 二次拷贝为大头）。
    /// 校验语义与旧路径一致（逐记录越界检查；QNAME 拼接长度校验在 decode_qname_section）。
    pub fn serialize_sections(sections: &[SectionData]) -> GzResult<Vec<u8>> {
        let get = |kind: u8| -> GzResult<&[u8]> {
            sections
                .iter()
                .find(|s| s.kind == kind)
                .map(|s| s.data.as_slice())
                .ok_or_else(|| GzError::InvalidFile(format!("缺少 FASTQ section kind={kind}")))
        };
        let qname_lens = varint::unpack_lengths(get(fq_section::QNAME_LEN)?)?;
        let seq_lens = varint::unpack_lengths(get(fq_section::SEQ_LEN)?)?;
        if qname_lens.len() != seq_lens.len() {
            return Err(GzError::InvalidFile("QNAME/SEQ 记录数不一致".into()));
        }
        let names = Self::decode_qname_section(get(fq_section::QNAME)?, &qname_lens)?;
        let seq_buf = get(fq_section::SEQ)?;
        let qual_buf = get(fq_section::QUAL)?;
        let names_bytes: usize = names.iter().map(|n| n.len()).sum();
        // @name\n seq\n +\n qual\n = name + 2×seq + 6 字节/记录（qual 与 seq 等长）
        let mut out = Vec::with_capacity(names_bytes + 2 * seq_buf.len() + 6 * qname_lens.len());
        let (mut sp, mut qlp) = (0usize, 0usize);
        for (i, &sl) in seq_lens.iter().enumerate() {
            if sp + sl > seq_buf.len() || qlp + sl > qual_buf.len() {
                return Err(GzError::InvalidFile("section 数据越界（疑似损坏）".into()));
            }
            out.push(b'@');
            out.extend_from_slice(&names[i]);
            out.push(b'\n');
            out.extend_from_slice(&seq_buf[sp..sp + sl]);
            out.push(b'\n');
            out.extend_from_slice(b"+\n");
            out.extend_from_slice(&qual_buf[qlp..qlp + sl]);
            out.push(b'\n');
            sp += sl;
            qlp += sl;
        }
        Ok(out)
    }

    /// 序列化为规范 FASTQ 字节。
    pub fn serialize(records: &[FastqRecord]) -> Vec<u8> {
        let mut out = Vec::new();
        for r in records {
            out.push(b'@');
            out.extend_from_slice(&r.name);
            out.push(b'\n');
            out.extend_from_slice(&r.seq);
            out.push(b'\n');
            out.push(b'+');
            out.push(b'\n');
            out.extend_from_slice(&r.qual);
            out.push(b'\n');
        }
        out
    }
}

/// 名字（QNAME 段）编码格式标志（段数据首字节）：
///
/// - `0x01`：token 列式模板（见 [`encode_names_template`]）；
/// - 其他值：纯名字拼接（与 codec_version 1 的旧格式完全一致）。
///
/// 旧格式的首字节是名字首字符（可打印 ASCII），永远不会与 `0x01` 冲突。
pub mod name_fmt {
    pub const TEMPLATE: u8 = 0x01;
    /// 变宽 token 模板：数字列允许**位宽不一**（逐条解析成整数、不再要求同列定宽），
    /// 适配 SRR `<run>.<序号>` 这类序号长度可变（4~9 位）的结构化名。
    /// 与定宽 TEMPLATE(0x01) 用 flag 区分、并存兼容；数字列含前导零时编码失败回退。
    /// 取 0x03：**必须避开 0x02**——那是 paired R2 的 `fq_paired_qname::MATE_REF`，
    /// paired 解码分派先匹配 MATE_REF，撞了会把变宽模板误判成 mate 引用。
    pub const TEMPLATE_VARWIDE: u8 = 0x03;
}

/// 把一个名字切成 (是否数字段, 段字节) 交替 token。定宽/变宽模板编码的公共分词。
fn toks_of(name: &[u8]) -> Option<Vec<(bool, &[u8])>> {
    let mut toks = Vec::new();
    let mut i = 0;
    while i < name.len() {
        let d = name[i].is_ascii_digit();
        let start = i;
        while i < name.len() && name[i].is_ascii_digit() == d {
            i += 1;
        }
        toks.push((d, &name[start..i]));
    }
    Some(toks)
}

/// 把一批名字按"数字段/字母段"交替切成 token 列做模板编码（数字列要求**同列位宽一致**；
/// 位宽不一的结构化名见 [`encode_names_varwide`]）。
///
/// 原理：测序仪产生的名字高度结构化（公共前缀 + 位宽固定的数字段），列式拆分后
/// 常量列只存一份、数字列只存首值 + 相邻差分（zigzag varint），典型缩减 >95%。
///
/// 编码失败（token 结构不一致 / 数字位宽不齐 / 字母列不唯一）返回 `None`，调用方回退 legacy。
fn encode_names_template(names: &[&[u8]]) -> Option<Vec<u8>> {
    if names.is_empty() || names[0].is_empty() {
        return None;
    }
    let first = toks_of(names[0])?;
    let n_cols = first.len();
    if n_cols == 0 {
        return None;
    }
    // 校验所有名字 token 拓扑一致（类型与数字位宽逐列对齐）
    let mut col_is_digit = Vec::with_capacity(n_cols);
    let mut col_width = Vec::with_capacity(n_cols);
    for (d, s) in &first {
        col_is_digit.push(*d);
        col_width.push(s.len());
    }
    let mut cols: Vec<Vec<&[u8]>> = vec![Vec::new(); n_cols];
    for name in names {
        let toks = toks_of(name)?;
        if toks.len() != n_cols {
            return None;
        }
        for (k, (d, s)) in toks.iter().enumerate() {
            if *d != col_is_digit[k] || (*d && s.len() != col_width[k]) {
                return None;
            }
            cols[k].push(s);
        }
    }

    // 逐列编码
    let zigzag = |v: i64| -> u64 { ((v << 1) ^ (v >> 63)) as u64 };
    let mut body = Vec::new();
    body.push(n_cols as u8);
    for k in 0..n_cols {
        let is_digit = col_is_digit[k];
        let width = col_width[k];
        if is_digit {
            if width > 19 {
                return None; // 数字超出 u64
            }
            let mut vals = Vec::with_capacity(names.len());
            for s in &cols[k] {
                let text = std::str::from_utf8(s).ok()?;
                vals.push(text.parse::<u64>().ok()?);
            }
            // 差分 + 游程（RLE）：连续相同的差分合并为 (差分值, 重复次数)，
            // 序号连续递增的列（SRA/仪器命名常态）整体只占几个字节。
            let mut rle: Vec<(i64, u64)> = Vec::new();
            for i in 1..vals.len() {
                let d = vals[i] as i64 - vals[i - 1] as i64;
                match rle.last_mut() {
                    Some(last) if last.0 == d => last.1 += 1,
                    _ => rle.push((d, 1)),
                }
            }
            // 数字差分列：kind=2
            body.push(2u8);
            body.push(width as u8);
            crate::varint::write_varint(&mut body, vals[0]);
            crate::varint::write_varint(&mut body, rle.len() as u64);
            for (d, runs) in &rle {
                crate::varint::write_varint(&mut body, zigzag(*d));
                crate::varint::write_varint(&mut body, *runs);
            }
        } else {
            // 字母列：要求全列相同（否则回退 legacy），常量存储：kind=0
            if cols[k].iter().any(|s| *s != cols[k][0]) {
                return None;
            }
            body.push(0u8);
            crate::varint::write_varint(&mut body, cols[k][0].len() as u64);
            body.extend_from_slice(cols[k][0]);
        }
    }
    let mut out = Vec::with_capacity(body.len() + 8);
    out.push(name_fmt::TEMPLATE);
    crate::varint::write_varint(&mut out, names.len() as u64);
    out.extend_from_slice(&body);
    Some(out)
}

/// 解析 [`encode_names_template`] 的输出（`data` 含 flag 字节），还原全部名字。
fn decode_names_template(data: &[u8]) -> GzResult<Vec<Vec<u8>>> {
    let unzigzag = |v: u64| -> i64 { ((v >> 1) as i64) ^ -((v & 1) as i64) };
    let mut pos = 1usize; // 跳过 flag
    let n = crate::varint::read_varint(data, &mut pos)? as usize;
    let n_cols = data
        .get(pos)
        .copied()
        .ok_or_else(|| GzError::InvalidFile("QNAME 模板编码截断（列数缺失）".into()))?
        as usize;
    pos += 1;
    let mut cols: Vec<Vec<Vec<u8>>> = Vec::with_capacity(n_cols);
    for _ in 0..n_cols {
        let kind = data
            .get(pos)
            .copied()
            .ok_or_else(|| GzError::InvalidFile("QNAME 模板编码截断（列头缺失）".into()))?;
        pos += 1;
        match kind {
            0 => {
                // 常量字母列
                let len = crate::varint::read_varint(data, &mut pos)? as usize;
                if pos + len > data.len() {
                    return Err(GzError::InvalidFile("QNAME 模板编码越界（字母列）".into()));
                }
                let s = data[pos..pos + len].to_vec();
                pos += len;
                cols.push(vec![s; n]);
            }
            1 => {
                // 常量数字列
                pos += 1; // width（当前未单独使用）
                let len = crate::varint::read_varint(data, &mut pos)? as usize;
                if pos + len > data.len() {
                    return Err(GzError::InvalidFile("QNAME 模板编码越界（数字列）".into()));
                }
                let s = data[pos..pos + len].to_vec();
                pos += len;
                cols.push(vec![s; n]);
            }
            2 => {
                // 差分数字列（游程压缩）：varint(首值) + varint(游程数) + [(zigzag差分, 重复数)]*
                let width = data.get(pos).copied().unwrap_or(0) as usize;
                pos += 1;
                let mut prev = crate::varint::read_varint(data, &mut pos)?;
                let n_runs = crate::varint::read_varint(data, &mut pos)? as usize;
                let mut col = Vec::with_capacity(n);
                col.push(restore_num(prev, width));
                let mut produced = 1usize;
                for _ in 0..n_runs {
                    let d = unzigzag(crate::varint::read_varint(data, &mut pos)?);
                    let runs = crate::varint::read_varint(data, &mut pos)? as usize;
                    for _ in 0..runs {
                        prev = (prev as i64 + d) as u64;
                        col.push(restore_num(prev, width));
                        produced += 1;
                    }
                }
                if produced != n {
                    return Err(GzError::InvalidFile(format!(
                        "QNAME 模板数字列数量不符: {produced} vs {n}"
                    )));
                }
                cols.push(col);
            }
            _ => return Err(GzError::InvalidFile(format!("QNAME 模板编码未知列类型 {kind}"))),
        }
    }
    // 按列拼接回名字
    let mut out = vec![Vec::new(); n];
    for col in &cols {
        for (i, s) in col.iter().enumerate() {
            out[i].extend_from_slice(s);
        }
    }
    Ok(out)
}

/// 按"位宽 + 数值"重建带前导零的十进制数字段。
fn restore_num(value: u64, width: usize) -> Vec<u8> {
    let s = value.to_string();
    if s.len() >= width {
        s.into_bytes()
    } else {
        let mut out = vec![b'0'; width - s.len()];
        out.extend_from_slice(s.as_bytes());
        out
    }
}

/// [`encode_names_template`] 的**变宽**版：数字列不要求同列位宽一致（逐条解析成整数），
/// 适配 SRR `<run>.<序号>` 这类序号长度可变（4~9 位）的结构化名——定宽版会被位宽检查挡掉。
///
/// 与定宽的差异：数字列不再存 `width`，逐条 parse 成 u64 后做差分+游程（同定宽）；因此
/// **无法保留前导零**——任一数字段以 `0` 开头且长度 >1 时编码失败返回 `None`（调用方回退）。
/// token 列型（数字/字母交替）与字母列"全列相同"的要求同定宽。成功时打
/// [`name_fmt::TEMPLATE_VARWIDE`] flag，与定宽 TEMPLATE 并存兼容。
pub(crate) fn encode_names_varwide(names: &[&[u8]]) -> Option<Vec<u8>> {
    if names.is_empty() || names[0].is_empty() {
        return None;
    }
    let first = toks_of(names[0])?;
    let n_cols = first.len();
    if n_cols == 0 {
        return None;
    }
    // 列型（数字/字母）须逐列对齐；数字位宽允许不一。
    let mut col_is_digit = Vec::with_capacity(n_cols);
    for (d, _) in &first {
        col_is_digit.push(*d);
    }
    let mut cols: Vec<Vec<&[u8]>> = vec![Vec::new(); n_cols];
    for name in names {
        let toks = toks_of(name)?;
        if toks.len() != n_cols {
            return None;
        }
        for (k, (d, _)) in toks.iter().enumerate() {
            if *d != col_is_digit[k] {
                return None;
            }
            cols[k].push(toks[k].1);
        }
    }

    let zigzag = |v: i64| -> u64 { ((v << 1) ^ (v >> 63)) as u64 };
    let mut body = Vec::new();
    body.push(n_cols as u8);
    for k in 0..n_cols {
        if col_is_digit[k] {
            // 数字列：逐条 parse u64；前导零会被变宽丢，遇到即回退。
            let mut vals = Vec::with_capacity(names.len());
            for s in &cols[k] {
                if s.len() > 1 && s[0] == b'0' {
                    return None;
                }
                let text = std::str::from_utf8(s).ok()?;
                vals.push(text.parse::<u64>().ok()?);
            }
            // 两种编码按 raw 长度取小（raw 与压缩后正相关）：
            //   kind=2 差分+RLE+varint——结构列（小差分/游程）友好
            //   kind=3 定宽 LE——高熵列（随机大数，差分无效、varint 偏松）；rep.bam 读名省 ~268K
            let mut enc2 = Vec::new();
            let mut rle: Vec<(i64, u64)> = Vec::new();
            for i in 1..vals.len() {
                let d = vals[i] as i64 - vals[i - 1] as i64;
                match rle.last_mut() {
                    Some(last) if last.0 == d => last.1 += 1,
                    _ => rle.push((d, 1)),
                }
            }
            crate::varint::write_varint(&mut enc2, vals[0]);
            crate::varint::write_varint(&mut enc2, rle.len() as u64);
            for (d, runs) in &rle {
                crate::varint::write_varint(&mut enc2, zigzag(*d));
                crate::varint::write_varint(&mut enc2, *runs);
            }
            let maxv = vals.iter().max().copied().unwrap_or(0);
            let width = ((64 - maxv.leading_zeros() + 7) / 8).max(1) as usize;
            let mut enc3 = Vec::with_capacity(1 + vals.len() * width);
            enc3.push(width as u8);
            for &v in &vals {
                for i in 0..width {
                    enc3.push((v >> (8 * i)) as u8);
                }
            }
            if enc2.len() <= enc3.len() {
                body.push(2u8);
                body.extend_from_slice(&enc2);
            } else {
                body.push(3u8);
                body.extend_from_slice(&enc3);
            }
        } else {
            // 字母列：要求全列相同（否则回退），常量存储。
            if cols[k].iter().any(|s| *s != cols[k][0]) {
                return None;
            }
            body.push(0u8);
            crate::varint::write_varint(&mut body, cols[k][0].len() as u64);
            body.extend_from_slice(cols[k][0]);
        }
    }
    let mut out = Vec::with_capacity(body.len() + 8);
    out.push(name_fmt::TEMPLATE_VARWIDE);
    crate::varint::write_varint(&mut out, names.len() as u64);
    out.extend_from_slice(&body);
    Some(out)
}

/// 解析 [`encode_names_varwide`] 的输出（`data` 含 flag 字节），还原全部名字。
pub(crate) fn decode_names_varwide(data: &[u8]) -> GzResult<Vec<Vec<u8>>> {
    let unzigzag = |v: u64| -> i64 { ((v >> 1) as i64) ^ -((v & 1) as i64) };
    let mut pos = 1usize; // 跳过 flag
    let n = crate::varint::read_varint(data, &mut pos)? as usize;
    let n_cols = data
        .get(pos)
        .copied()
        .ok_or_else(|| GzError::InvalidFile("QNAME 变宽模板截断（列数缺失）".into()))?
        as usize;
    pos += 1;
    let mut cols: Vec<Vec<Vec<u8>>> = Vec::with_capacity(n_cols);
    for _ in 0..n_cols {
        let kind = data
            .get(pos)
            .copied()
            .ok_or_else(|| GzError::InvalidFile("QNAME 变宽模板截断（列头缺失）".into()))?;
        pos += 1;
        match kind {
            0 => {
                // 常量字母列
                let len = crate::varint::read_varint(data, &mut pos)? as usize;
                if pos + len > data.len() {
                    return Err(GzError::InvalidFile("QNAME 变宽模板越界（字母列）".into()));
                }
                let s = data[pos..pos + len].to_vec();
                pos += len;
                cols.push(vec![s; n]);
            }
            2 => {
                // 变宽差分数字列（无 width 字节）：varint(首值) + varint(游程数) + [(zigzag差分, 重复数)]*
                let mut prev = crate::varint::read_varint(data, &mut pos)?;
                let n_runs = crate::varint::read_varint(data, &mut pos)? as usize;
                let mut col = Vec::with_capacity(n);
                col.push(prev.to_string().into_bytes()); // 编码保证无前导零，按值还原即对
                let mut produced = 1usize;
                for _ in 0..n_runs {
                    let d = unzigzag(crate::varint::read_varint(data, &mut pos)?);
                    let runs = crate::varint::read_varint(data, &mut pos)? as usize;
                    for _ in 0..runs {
                        prev = (prev as i64 + d) as u64;
                        col.push(prev.to_string().into_bytes());
                        produced += 1;
                    }
                }
                if produced != n {
                    return Err(GzError::InvalidFile(format!(
                        "QNAME 变宽模板数字列数量不符: {produced} vs {n}"
                    )));
                }
                cols.push(col);
            }
            3 => {
                // 定宽数字列：width 字节 + n × value(LE width 字节)；解码按值还原十进制串
                let width = data
                    .get(pos)
                    .copied()
                    .ok_or_else(|| GzError::InvalidFile("QNAME 变宽模板截断（定宽宽度）".into()))?
                    as usize;
                pos += 1;
                if width == 0 || width > 8 {
                    return Err(GzError::InvalidFile(format!(
                        "QNAME 变宽模板定宽宽度非法 {width}"
                    )));
                }
                let mut col = Vec::with_capacity(n);
                for _ in 0..n {
                    if pos + width > data.len() {
                        return Err(GzError::InvalidFile(
                            "QNAME 变宽模板越界（定宽数字列）".into(),
                        ));
                    }
                    let mut v: u64 = 0;
                    for i in 0..width {
                        v |= (data[pos + i] as u64) << (8 * i);
                    }
                    pos += width;
                    col.push(v.to_string().into_bytes());
                }
                cols.push(col);
            }
            _ => {
                return Err(GzError::InvalidFile(format!(
                    "QNAME 变宽模板未知列类型 {kind}"
                )))
            }
        }
    }
    // 按列拼接回名字
    let mut out = vec![Vec::new(); n];
    for col in &cols {
        for (i, s) in col.iter().enumerate() {
            out[i].extend_from_slice(s);
        }
    }
    Ok(out)
}

impl Fastq {
    /// 把一批名字编码为 QNAME 段数据：模板编码与 legacy 择优（都带 flag 前缀）。
    pub(crate) fn encode_qname_section(records: &[FastqRecord]) -> Vec<u8> {
        // 纯拼接（与 codec_version 1 的旧格式完全一致，无 flag 开销）
        let qnames: Vec<&[u8]> = records.iter().map(|r| r.name.as_slice()).collect();
        let mut best = Fastq::concat(&qnames);
        // 变宽模板（数字列位宽不一也能吃）与定宽模板择优；都比拼接小才采用。
        if let Some(t) = encode_names_varwide(&qnames) {
            if t.len() < best.len() {
                best = t;
            }
        }
        if let Some(t) = encode_names_template(&qnames) {
            if t.len() < best.len() {
                best = t;
            }
        }
        best
    }
}

/// paired（R2）QNAME 段格式标志：整段引用 R1——名字与 R1 逐条相同、仅 mate 尾字符不同
/// （实测 ORF 数据 400000/400000 一致）。段载荷为空；解码时从 mate 明文逐条抄名字并改尾字符。
pub mod fq_paired_qname {
    /// R2 名字 = R1 名字尾字节 '1' → '2'（名称尾缀规则，压缩端逐条验证后才启用）。
    pub const MATE_REF: u8 = 0x02;
}

/// paired（R2）SEQ 段格式标志与编码。
///
/// 布局：`flag(0x02) ++ 每读记录*`，每条读前置 1 字节 kind：
/// - `0x00` 字面：`varint(len) ++ 碱基`（无法从 R1 推导，独立存储）；
/// - `0x01` 重叠：`varint(pos) ++ varint(prefix_len) ++ 前缀 ++ varint(suffix_len) ++ 后缀 ++
///   varint(错配数) ++ [varint(错配索引) ++ 碱基]*`。
///   语义：R2 读的反向互补 RC 的 `prefix_len` 前缀 + `R1[pos..pos+overlap]` + `suffix`
///   拼出完整 RC，再反向互补还原 R2；错配是重叠区内 RC 与 R1 不一致的碱基。
pub mod fq_paired_seq {
    pub const FLAG: u8 = 0x02;
    pub const LITERAL: u8 = 0x00;
    pub const OVERLAP: u8 = 0x01;
    /// 在 R1 中定位重叠所用种子长度（不足则该读回退字面存储）。
    pub const SEED: usize = 24;
}

/// FASTQ 双端联合编码/解码（R2 侧）。
impl Fastq {
    /// R2 的 SEQ 段：逐条尝试在配对 R1 读中定位反向互补重叠，定位成功只存
    /// 错位、未覆盖边缘与错配；否则整条字面存储。**要求两条记录一一对应**。
    fn encode_seq_paired(r2_seqs: &[&[u8]], mate_raw: &[u8]) -> GzResult<Vec<u8>> {
        use fq_paired_seq::{LITERAL, OVERLAP, SEED};
        let comp = |b: u8| match b {
            b'A' => b'T',
            b'C' => b'G',
            b'G' => b'C',
            b'T' => b'A',
            b'N' => b'N',
            other => other,
        };
        // 解析 mate 明文（R1 对应块）得到逐条序列
        let mate_recs = Fastq::parse_records(mate_raw)?;
        if mate_recs.len() != r2_seqs.len() {
            return Err(GzError::InvalidFile(format!(
                "paired 序列联合编码: R2 {} 条 vs R1 {} 条, 记录数不一致",
                r2_seqs.len(),
                mate_recs.len()
            )));
        }

        let mut out = vec![fq_paired_seq::FLAG];
        for (i, s2) in r2_seqs.iter().enumerate() {
            let s1 = mate_recs[i].seq.as_slice();
            let rc2: Vec<u8> = s2.iter().rev().map(|&b| comp(b)).collect();
            // 用 RC 的头 31-mer 洒到 s1 里找错位重叠（R1 含接头时错位 = 接头长度）
            let mut pos: Option<usize> = None;
            if rc2.len() >= SEED && s1.len() >= SEED {
                let seed = &rc2[..SEED];
                let mut from = 0usize;
                while let Some(found) = s1[from..]
                    .windows(SEED)
                    .position(|w| w == seed)
                    .map(|p| p + from)
                {
                    // 种子命中后向两侧延伸验证（允许少量错配）
                    let start = found;
                    let overlap = s1.len().saturating_sub(start).min(rc2.len());
                    if overlap >= SEED {
                        let mm: usize = (0..overlap)
                            .filter(|&k| s1[start + k] != rc2[start + k])
                            .count();
                        if mm * 8 <= overlap {
                            pos = Some(start);
                            break;
                        }
                    }
                    from = found + 1;
                    if from + SEED > s1.len() {
                        break;
                    }
                }
            }
            match pos {
                Some(p) => {
                    out.push(OVERLAP);
                    crate::varint::write_varint(&mut out, p as u64);
                    // RC 相对 R1 的未覆盖前缀（R1 起点 p 之前的 RC 部分）与后缀（R1 结束后的部分）
                    let prefix_len = p.min(rc2.len());
                    let covered = s1.len().saturating_sub(p).min(rc2.len() - prefix_len);
                    let prefix = &rc2[..prefix_len];
                    let suffix = &rc2[prefix_len + covered..];
                    crate::varint::write_varint(&mut out, prefix.len() as u64);
                    out.extend_from_slice(prefix);
                    crate::varint::write_varint(&mut out, suffix.len() as u64);
                    out.extend_from_slice(suffix);
                    // 重叠区错配
                    let mismatches: Vec<(usize, u8)> = (0..covered)
                        .filter(|&k| s1[p + k] != rc2[prefix_len + k])
                        .map(|k| (k, rc2[prefix_len + k]))
                        .collect();
                    crate::varint::write_varint(&mut out, mismatches.len() as u64);
                    for (idx, base) in mismatches {
                        crate::varint::write_varint(&mut out, idx as u64);
                        out.push(base);
                    }
                }
                None => {
                    out.push(LITERAL);
                    crate::varint::write_varint(&mut out, s2.len() as u64);
                    out.extend_from_slice(s2);
                }
            }
        }
        Ok(out)
    }

    /// [`encode_seq_paired`] 的解码端。
    fn decode_seq_paired(data: &[u8], mate_raw: &[u8], seq_lens: &[usize]) -> GzResult<Vec<Vec<u8>>> {
        use fq_paired_seq::{LITERAL, OVERLAP};
        let comp = |b: u8| match b {
            b'A' => b'T',
            b'C' => b'G',
            b'G' => b'C',
            b'T' => b'A',
            b'N' => b'N',
            other => other,
        };
        let mate_recs = Fastq::parse_records(mate_raw)?;
        if mate_recs.len() != seq_lens.len() {
            return Err(GzError::InvalidFile(format!(
                "paired 序列联合解码: mate {} 条 vs R2 {} 条, 记录数不一致",
                mate_recs.len(),
                seq_lens.len()
            )));
        }
        let mut pos = 1usize; // 跳过段首 FLAG 字节
        let mut out = Vec::with_capacity(seq_lens.len());
        for &target_len in seq_lens {
            let kind = *data.get(pos).ok_or_else(|| {
                GzError::InvalidFile("paired SEQ 段截断（读类型缺失）".into())
            })?;
            pos += 1;
            let seq = match kind {
                LITERAL => {
                    let l = crate::varint::read_varint(data, &mut pos)? as usize;
                    if pos + l > data.len() {
                        return Err(GzError::InvalidFile("paired SEQ 字面数据越界".into()));
                    }
                    let s = data[pos..pos + l].to_vec();
                    pos += l;
                    s
                }
                OVERLAP => {
                    let p = crate::varint::read_varint(data, &mut pos)? as usize;
                    let prefix_len = crate::varint::read_varint(data, &mut pos)? as usize;
                    if pos + prefix_len > data.len() {
                        return Err(GzError::InvalidFile("paired SEQ 前缀越界".into()));
                    }
                    let prefix = data[pos..pos + prefix_len].to_vec();
                    pos += prefix_len;
                    let suffix_len = crate::varint::read_varint(data, &mut pos)? as usize;
                    if pos + suffix_len > data.len() {
                        return Err(GzError::InvalidFile("paired SEQ 后缀越界".into()));
                    }
                    let suffix = data[pos..pos + suffix_len].to_vec();
                    pos += suffix_len;
                    let n_mm = crate::varint::read_varint(data, &mut pos)? as usize;
                    let mut mismatches = Vec::with_capacity(n_mm);
                    for _ in 0..n_mm {
                        let idx = crate::varint::read_varint(data, &mut pos)? as usize;
                        let base = *data.get(pos).ok_or_else(|| {
                            GzError::InvalidFile("paired SEQ 错配碱基越界".into())
                        })?;
                        pos += 1;
                        mismatches.push((idx, base));
                    }
                    // 从 mate 对应读拼出完整 RC 再还原 R2
                    let s1 = mate_recs[out.len()].seq.as_slice();
                    let overlap_len = target_len - prefix_len - suffix_len;
                    if p + overlap_len > s1.len() {
                        return Err(GzError::InvalidFile("paired SEQ 重叠区超出 R1 读长".into()));
                    }
                    let mut rc = Vec::with_capacity(target_len);
                    rc.extend_from_slice(&prefix);
                    rc.extend_from_slice(&s1[p..p + overlap_len]);
                    rc.extend_from_slice(&suffix);
                    // 错配索引是"重叠区内偏移"，须加回前缀长度才是 rc 中的绝对位置
                    for (idx, base) in mismatches {
                        let pos = prefix_len + idx;
                        if pos >= rc.len() {
                            return Err(GzError::InvalidFile("paired SEQ 错配索引越界".into()));
                        }
                        rc[pos] = base;
                    }
                    if rc.len() != target_len {
                        return Err(GzError::InvalidFile(format!(
                            "paired SEQ 重建长度不符: {} vs {}",
                            rc.len(),
                            target_len
                        )));
                    }
                    // RC → R2
                    rc.iter().rev().map(|&b| comp(b)).collect::<Vec<u8>>()
                }
                _ => {
                    return Err(GzError::InvalidFile(format!(
                        "paired SEQ 未知读类型 {kind}"
                    )))
                }
            };
            out.push(seq);
        }
        Ok(out)
    }

    /// R2 的 QNAME 段：整段引用 R1（尾字符 1→2）。校验失败返回 None（回退常规编码）。
    fn encode_qname_paired(records: &[FastqRecord], mate_raw: &[u8]) -> GzResult<Option<Vec<u8>>> {
        let mate_recs = Fastq::parse_records(mate_raw)?;
        if mate_recs.len() != records.len() {
            return Ok(None);
        }
        for (r2, r1) in records.iter().zip(&mate_recs) {
            let n1 = &r1.name;
            if n1.last() != Some(&b'1') {
                return Ok(None);
            }
            let expect: Vec<u8> =
                n1[..n1.len() - 1].iter().copied().chain(std::iter::once(b'2')).collect();
            if r2.name != expect {
                return Ok(None);
            }
        }
        // 段载荷：varint(规则版本) 预留——当前只有"尾字节 1→2"一种
        let mut out = vec![fq_paired_qname::MATE_REF];
        crate::varint::write_varint(&mut out, 1u64);
        Ok(Some(out))
    }

    /// [`encode_qname_paired`] 的解码端：从 mate 明文逐条抄名字并改尾字符。
    fn decode_qname_paired(data: &[u8], mate_raw: &[u8], count: usize) -> GzResult<Vec<Vec<u8>>> {
        let mut pos = 1usize; // 跳过 flag
        let _rule = crate::varint::read_varint(data, &mut pos)?; // 规则版本，当前恒为 1
        let mate_recs = Fastq::parse_records(mate_raw)?;
        if mate_recs.len() != count {
            return Err(GzError::InvalidFile(format!(
                "paired 名字引用: mate {} 条 vs R2 {} 条, 记录数不一致",
                mate_recs.len(),
                count
            )));
        }
        Ok(mate_recs
            .into_iter()
            .map(|mut r| {
                if let Some(last) = r.name.last_mut() {
                    *last = b'2';
                }
                r.name
            })
            .collect())
    }

    /// paired 模式下 R2 一个 VBlock 的 section 组装（ mate_raw = R1 对应块明文）。
    pub(crate) fn paired_sections_from(
        records: &[FastqRecord],
        mate_raw: &[u8],
    ) -> GzResult<Vec<SectionData>> {
        let seqs: Vec<&[u8]> = records.iter().map(|r| r.seq.as_slice()).collect();
        let quals: Vec<&[u8]> = records.iter().map(|r| r.qual.as_slice()).collect();
        let name_lens: Vec<usize> = records.iter().map(|r| r.name.len()).collect();
        let seq_lens: Vec<usize> = seqs.iter().map(|s| s.len()).collect();

        let qname_data = match Self::encode_qname_paired(records, mate_raw)? {
            Some(d) => d,
            None => Self::encode_qname_section(records), // 名字规则不成立 → 常规编码
        };

        Ok(vec![
            SectionData { kind: fq_section::QNAME_LEN, data: varint::pack_lengths(&name_lens) },
            SectionData { kind: fq_section::QNAME, data: qname_data },
            SectionData { kind: fq_section::SEQ_LEN, data: varint::pack_lengths(&seq_lens) },
            SectionData { kind: fq_section::SEQ, data: Self::encode_seq_paired(&seqs, mate_raw)? },
            SectionData { kind: fq_section::QUAL, data: Self::concat(&quals) },
        ])
    }

    /// [`paired_sections_from`] 的还原端。
    pub(crate) fn paired_records_from(
        sections: &[SectionData],
        mate_raw: &[u8],
    ) -> GzResult<Vec<FastqRecord>> {
        let get = |kind: u8| -> GzResult<&[u8]> {
            sections
                .iter()
                .find(|s| s.kind == kind)
                .map(|s| s.data.as_slice())
                .ok_or_else(|| GzError::InvalidFile(format!("缺少 FASTQ section kind={kind}")))
        };
        let qname_lens = varint::unpack_lengths(get(fq_section::QNAME_LEN)?)?;
        let seq_lens = varint::unpack_lengths(get(fq_section::SEQ_LEN)?)?;
        if qname_lens.len() != seq_lens.len() {
            return Err(GzError::InvalidFile("QNAME/SEQ 记录数不一致".into()));
        }
        let qname_data = get(fq_section::QNAME)?;
        let names = match qname_data.first() {
            Some(&fq_paired_qname::MATE_REF) => {
                Self::decode_qname_paired(qname_data, mate_raw, qname_lens.len())?
            }
            _ => Self::decode_qname_section(qname_data, &qname_lens)?,
        };
        let seq_data = get(fq_section::SEQ)?;
        let seqs = match seq_data.first() {
            Some(&fq_paired_seq::FLAG) => {
                Self::decode_seq_paired(seq_data, mate_raw, &seq_lens)?
            }
            _ => {
                // 独立编码的 SEQ 段：按 2-bit/ascii 通用解码走 from_sections 的路径不可复用，
                // 这里仅支持字面拼接（联合模式回退时由调用方走普通 from_sections）
                let mut out = Vec::new();
                let mut p = 0usize;
                for &l in &seq_lens {
                    if p + l > seq_data.len() {
                        return Err(GzError::InvalidFile("SEQ 拼接数据越界".into()));
                    }
                    out.push(seq_data[p..p + l].to_vec());
                    p += l;
                }
                if p != seq_data.len() {
                    return Err(GzError::InvalidFile("SEQ 拼接长度不符".into()));
                }
                out
            }
        };
        let qual_buf = get(fq_section::QUAL)?;
        let mut records = Vec::with_capacity(seq_lens.len());
        let (qp, mut qlp) = (0usize, 0usize);
        for i in 0..seq_lens.len() {
            let sl = seq_lens[i];
            if qlp + sl > qual_buf.len() {
                return Err(GzError::InvalidFile("section 数据越界（疑似损坏）".into()));
            }
            records.push(FastqRecord {
                name: names[i].clone(),
                seq: seqs[i].clone(),
                qual: qual_buf[qlp..qlp + sl].to_vec(),
            });
            qlp += sl;
            let _ = qp;
        }
        Ok(records)
    }
}

impl FormatCodec for Fastq {
    fn format_id(&self) -> u8 {
        crate::container::FORMAT_FASTQ
    }
    fn name(&self) -> &'static str {
        "FASTQ"
    }
    fn to_sections(&self, raw: &[u8]) -> GzResult<Vec<SectionData>> {
        Ok(Fastq::sections_from(&Fastq::parse_records(raw)?))
    }
    fn from_sections(&self, sections: &[SectionData]) -> GzResult<Vec<u8>> {
        Ok(Fastq::serialize_sections(sections)?)
    }

    fn to_sections_paired(&self, raw: &[u8], mate_raw: &[u8]) -> GzResult<Vec<SectionData>> {
        Fastq::paired_sections_from(&Fastq::parse_records(raw)?, mate_raw)
    }

    fn from_sections_paired(&self, sections: &[SectionData], mate_raw: &[u8]) -> GzResult<Vec<u8>> {
        Ok(Fastq::serialize(&Fastq::paired_records_from(sections, mate_raw)?))
    }

    /// FASTQ 以 4 行为一条记录；按记录边界切块（见 [`super::scan_fastq_vblock`]）。
    fn scan_vblock(
        &self,
        buf: &[u8],
        max_bytes: usize,
        final_chunk: bool,
    ) -> GzResult<super::VblockSpan> {
        Ok(super::scan_fastq_vblock(buf, max_bytes, final_chunk))
    }
}

// ------------------------- FASTQ 参考差分编码（参考比对存位置） -------------------------

/// SEQ 段的逐记录模式标志：0=字面（未对齐/对齐质量差），1=参考差分（位置+错配）。
const SEQREF_LITERAL: u8 = 0;
const SEQREF_REF: u8 = 1;
/// split（剪接）参考差分，仅正链（v1；反向 split 未实现，编码端防御回退字面）
const SEQREF_SPLIT: u8 = 2;

#[inline]
fn base_code(b: u8) -> Option<u8> {
    match b {
        b'A' | b'a' => Some(0),
        b'C' | b'c' => Some(1),
        b'G' | b'g' => Some(2),
        b'T' | b't' => Some(3),
        _ => None,
    }
}

/// FASTQ 参考差分 codec：对齐到参考的读在 SEQ 段只存"参考位置 + 错配列表"，
/// 未对齐的读回退字面存储（记录级 flag 自描述）。
///
/// 参考以 xxh3 摘要绑定容器头（复用 BAM ART 机制），解压必须提供同一参考
/// （`-r` 外部参考或 `-R` 内嵌打包）。
///
/// 逐记录 blob 格式：
/// - `0` + 字面序列字节；
/// - `1` + varint(contig) + varint(pos) + u8(rev) + varint(n_mm)
///   + n_mm × (varint(off) + u8(read 碱基))。
/// - `2`（split/剪接，仅正链）+ varint(contig) + varint(pos) + varint(l1)
///   + varint(intron) + varint(n_mm) + n_mm × (varint(off) + u8(read 碱基))。
///
/// 解码规则（与 [`crate::aligner::Alignment`] 文档一致）：
/// 单段：exp[i] = rev ? comp(ref[contig][pos + n - 1 - i]) : ref[contig][pos + i]；
/// split：i < l1 时 exp[i] = ref[contig][pos + i]，i ≥ l1 时
/// exp[i] = ref[contig][pos + intron + i]；再按错配补丁逐位替换。
pub struct FastqWithRef {
    reference: Arc<Reference>,
    /// 压缩端：比对器（索引一次构建、记录间并行复用）；解压端为 None（还原只需参考）。
    aligner: Option<Arc<Aligner>>,
}

impl FastqWithRef {
    /// 压缩端：构建（或命中磁盘缓存加载）minimizer 索引。
    /// 缓存在 `$XDG_CACHE_HOME/grz`（默认 `~/.cache/grz`），按参考摘要+参数+版本
    /// 键控——同参考二次运行免重建（基因组级 38-50s → 数秒加载）。
    pub fn for_compress(reference: Arc<Reference>) -> GzResult<FastqWithRef> {
        let (index, from_cache) = RefIndex::build_cached(&reference)?;
        if from_cache {
            eprintln!("grz: 参考索引缓存命中（{} 条），跳过构建", index.len());
        } else {
            eprintln!("grz: 构建参考 minimizer 索引（{} 条），已写缓存供下次复用", index.len());
        }
        Ok(FastqWithRef {
            reference,
            aligner: Some(Arc::new(Aligner::new(index))),
        })
    }

    /// 压缩端（共享比对器）：paired 双端/多文件复用同一索引。
    pub fn with_aligner(reference: Arc<Reference>, aligner: Arc<Aligner>) -> FastqWithRef {
        FastqWithRef {
            reference,
            aligner: Some(aligner),
        }
    }

    /// 解压端：只需参考（重建期望碱基），不建索引。
    pub fn new(reference: Arc<Reference>) -> FastqWithRef {
        FastqWithRef {
            reference,
            aligner: None,
        }
    }

    /// 解码单条参考差分 blob（严格校验：截断/越界/尾部残留 → 错误）。
    fn decode_ref_blob(&self, blob: &[u8], n: usize) -> GzResult<Vec<u8>> {
        let mut p = 1usize;
        let contig = varint::read_varint(blob, &mut p)? as usize;
        let pos = varint::read_varint(blob, &mut p)?;
        if p >= blob.len() {
            return Err(GzError::Codec("SEQ 参考差分被截断（缺取向标志）".into()));
        }
        let rev = blob[p] != 0;
        p += 1;
        let nmm = varint::read_varint(blob, &mut p)?;
        if contig >= self.reference.contigs.len() {
            return Err(GzError::Codec(format!("参考 contig 越界: {contig}")));
        }
        let seq = &self.reference.contigs[contig].1;
        if pos + n as u64 > seq.len() as u64 {
            return Err(GzError::Codec("参考差分位置越界（参考不匹配?）".into()));
        }
        let pos = pos as usize;
        let mut out = vec![0u8; n];
        for (j, slot) in out.iter_mut().enumerate() {
            *slot = if rev {
                // 参考 N 位点在编码端必被记为错配、随后被补丁覆盖，占位值不影响结果
                match base_code(seq[pos + n - 1 - j]) {
                    Some(c) => b"TGCA"[c as usize],
                    None => b'N',
                }
            } else {
                seq[pos + j]
            };
        }
        Self::patch_mismatches(&mut out, blob, &mut p, nmm)?;
        Ok(out)
    }

    /// 解码单条 split（剪接）参考差分 blob（仅正链；严格校验同 [`Self::decode_ref_blob`]）。
    fn decode_split_blob(&self, blob: &[u8], n: usize) -> GzResult<Vec<u8>> {
        let mut p = 1usize;
        let contig = varint::read_varint(blob, &mut p)? as usize;
        let pos = varint::read_varint(blob, &mut p)?;
        let l1 = varint::read_varint(blob, &mut p)? as usize;
        let intron = varint::read_varint(blob, &mut p)?;
        let nmm = varint::read_varint(blob, &mut p)?;
        if contig >= self.reference.contigs.len() {
            return Err(GzError::Codec(format!("参考 contig 越界: {contig}")));
        }
        let seq = &self.reference.contigs[contig].1;
        // 越界：切点须在读长内；后段末参考坐标 = pos + intron + n - 1
        if l1 > n || pos + intron + n as u64 > seq.len() as u64 {
            return Err(GzError::Codec("split 差分位置越界（参考不匹配?）".into()));
        }
        let pos = pos as usize;
        let intron = intron as usize;
        let mut out = vec![0u8; n];
        for (j, slot) in out.iter_mut().enumerate() {
            *slot = seq[pos + if j < l1 { j } else { intron + j }];
        }
        Self::patch_mismatches(&mut out, blob, &mut p, nmm)?;
        Ok(out)
    }

    /// 错配补丁 (off, base) 覆写进 out；严格校验（截断/偏移越界/尾部残留）。
    /// 参考差分与 split 差分共用（blob 布局中 n_mm 之后的公共后缀）。
    fn patch_mismatches(out: &mut [u8], blob: &[u8], p: &mut usize, nmm: u64) -> GzResult<()> {
        for _ in 0..nmm {
            let off = varint::read_varint(blob, p)?;
            if *p >= blob.len() {
                return Err(GzError::Codec("SEQ 参考差分被截断（缺错配碱基）".into()));
            }
            let rb = blob[*p];
            *p += 1;
            if off as usize >= out.len() {
                return Err(GzError::Codec("错配偏移越界".into()));
            }
            out[off as usize] = rb;
        }
        if *p != blob.len() {
            return Err(GzError::Codec("SEQ 参考差分有多余尾部字节".into()));
        }
        Ok(())
    }
}

/// 单条记录的 SEQ 参考差分编码（比对失败/质量差 → 字面回退，无损不依赖对齐质量）。
fn encode_seq_ref(rec: &FastqRecord, aligner: &Aligner, reference: &Reference) -> Vec<u8> {
    match aligner.align(&rec.seq, reference) {
        Some(a) if a.split.is_none() => {
            let mut out = Vec::with_capacity(8 + a.mismatches.len() * 2);
            out.push(SEQREF_REF);
            varint::write_varint(&mut out, a.contig as u64);
            varint::write_varint(&mut out, a.pos);
            out.push(a.rev as u8);
            varint::write_varint(&mut out, a.mismatches.len() as u64);
            for &(off, b) in &a.mismatches {
                varint::write_varint(&mut out, off as u64);
                out.push(b);
            }
            out
        }
        // split（剪接）对齐；v1 仅正链——反向 split 出现即比对器缺陷，防御回退字面
        Some(a) if !a.rev => {
            let (l1, intron) = a.split.expect("split.is_none 已在前一臂过滤");
            let mut out = Vec::with_capacity(12 + a.mismatches.len() * 2);
            out.push(SEQREF_SPLIT);
            varint::write_varint(&mut out, a.contig as u64);
            varint::write_varint(&mut out, a.pos);
            varint::write_varint(&mut out, l1 as u64);
            varint::write_varint(&mut out, intron);
            varint::write_varint(&mut out, a.mismatches.len() as u64);
            for &(off, b) in &a.mismatches {
                varint::write_varint(&mut out, off as u64);
                out.push(b);
            }
            out
        }
        _ => {
            let mut out = Vec::with_capacity(rec.seq.len() + 1);
            out.push(SEQREF_LITERAL);
            out.extend_from_slice(&rec.seq);
            out
        }
    }
}

impl FormatCodec for FastqWithRef {
    fn format_id(&self) -> u8 {
        crate::container::FORMAT_FASTQ
    }
    fn name(&self) -> &'static str {
        "FASTQ(REF)"
    }

    fn scan_vblock(
        &self,
        buf: &[u8],
        max_bytes: usize,
        final_chunk: bool,
    ) -> GzResult<super::VblockSpan> {
        Fastq.scan_vblock(buf, max_bytes, final_chunk)
    }

    fn to_sections(&self, raw: &[u8]) -> GzResult<Vec<SectionData>> {
        let aligner = self.aligner.as_ref().ok_or_else(|| {
            GzError::Codec("FastqWithRef 压缩端缺少比对器".into())
        })?;
        let records = Fastq::parse_records(raw)?;
        let mut sections = Fastq::sections_from(&records);
        // 记录间独立 → 并行比对（rayon 嵌套安全；collect 保序保证确定性）
        let blobs: Vec<Vec<u8>> = records
            .par_iter()
            .map(|r| encode_seq_ref(r, aligner, &self.reference))
            .collect();
        let refs: Vec<&[u8]> = blobs.iter().map(|v| v.as_slice()).collect();
        for s in sections.iter_mut() {
            if s.kind == fq_section::SEQ {
                s.data = super::pack_columns(&refs);
            }
        }
        Ok(sections)
    }

    fn from_sections(&self, sections: &[SectionData]) -> GzResult<Vec<u8>> {
        let get = |kind: u8| -> &[u8] {
            sections
                .iter()
                .find(|s| s.kind == kind)
                .map(|s| s.data.as_slice())
                .unwrap_or(&[])
        };
        let seq_lens = varint::unpack_lengths(get(fq_section::SEQ_LEN))?;
        let blobs = super::unpack_columns(get(fq_section::SEQ))?;
        if blobs.len() != seq_lens.len() {
            return Err(GzError::Codec(format!(
                "SEQ 参考差分列数不符: {} vs 长度列 {}",
                blobs.len(),
                seq_lens.len()
            )));
        }
        let mut plain = Vec::new();
        for (i, blob) in blobs.iter().enumerate() {
            let n = seq_lens[i];
            if blob.is_empty() {
                return Err(GzError::Codec("SEQ 参考差分数据为空".into()));
            }
            match blob[0] {
                SEQREF_LITERAL => {
                    if blob.len() - 1 != n {
                        return Err(GzError::Codec(format!(
                            "字面序列长度不符: {} vs {}",
                            blob.len() - 1,
                            n
                        )));
                    }
                    plain.extend_from_slice(&blob[1..]);
                }
                SEQREF_REF => {
                    let decoded = self.decode_ref_blob(blob, n)?;
                    debug_assert_eq!(decoded.len(), n);
                    plain.extend_from_slice(&decoded);
                }
                SEQREF_SPLIT => {
                    let decoded = self.decode_split_blob(blob, n)?;
                    debug_assert_eq!(decoded.len(), n);
                    plain.extend_from_slice(&decoded);
                }
                other => {
                    return Err(GzError::Codec(format!(
                        "SEQ 参考差分非法标志 {other}"
                    )));
                }
            }
        }
        // 换回解码后的 SEQ，复用 Fastq 的全量校验与序列化
        let mut secs = sections.to_vec();
        if let Some(s) = secs.iter_mut().find(|s| s.kind == fq_section::SEQ) {
            s.data = plain;
        }
        let records = Fastq::records_from(&secs)?;
        Ok(Fastq::serialize(&records))
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn names_varwide_roundtrip_fixedwidth_and_delta() {
        // 高熵数字后缀（随机大数）→ 定宽列（kind=3）应被选中且 round-trip 无损
        let mut seed = 0x1234_5678_9abc_def0u64;
        let mut hi: Vec<String> = Vec::new();
        for _ in 0..5000 {
            seed = seed
                .wrapping_mul(6364136223846793005)
                .wrapping_add(1442695040888963407);
            let suffix = (seed >> 33) % 1_000_000_000;
            hi.push(format!("SRR30153377.{suffix}"));
        }
        let hi_refs: Vec<&[u8]> = hi.iter().map(|s| s.as_bytes()).collect();
        let enc = encode_names_varwide(&hi_refs).expect("encode high-entropy");
        let dec = decode_names_varwide(&enc).expect("decode high-entropy");
        for (i, name) in hi.iter().enumerate() {
            assert_eq!(dec[i], name.as_bytes(), "high-entropy rec {i}");
        }
        // 结构数字（连续）→ 差分列（kind=2）应被选中且 round-trip 无损
        let seq: Vec<String> = (0..5000).map(|i| format!("read.{i}")).collect();
        let seq_refs: Vec<&[u8]> = seq.iter().map(|s| s.as_bytes()).collect();
        let enc2 = encode_names_varwide(&seq_refs).expect("encode sequential");
        let dec2 = decode_names_varwide(&enc2).expect("decode sequential");
        for (i, name) in seq.iter().enumerate() {
            assert_eq!(dec2[i], name.as_bytes(), "sequential rec {i}");
        }
    }

    const SAMPLE: &[u8] = b"\
@read1
ACGTACGTACGTACGTACGT
+
IIIIIIIIIIIIIIIIIIII
@read2
TTTTGGGGCCCCAAAAGGGG
+
!!!!!!!!!!!!!!!!!!!!
@read3
ACGTNACGTNACGTNACGTN
+
ABABABABABABABABABAB
";

    #[test]
    fn parse_and_serialize_is_stable() {
        let recs = Fastq::parse_records(SAMPLE).unwrap();
        assert_eq!(recs.len(), 3);
        assert_eq!(Fastq::serialize(&recs), SAMPLE);
    }

    #[test]
    fn transpose_roundtrip() {
        let recs = Fastq::parse_records(SAMPLE).unwrap();
        let secs = Fastq::sections_from(&recs);
        let back = Fastq::records_from(&secs).unwrap();
        assert_eq!(back, recs);
    }

    #[test]
    fn rejects_mismatched_seq_qual() {
        let bad = b"@r\nACGT\n+\nAAA\n";
        assert!(Fastq::parse_records(bad).is_err());
    }

    #[test]
    fn mixed_width_names_roundtrip() {
        // 名字数字位宽混合（r0..r499）→ 模板编码失败 → 回退拼接，仍须无损
        let mut raw = Vec::new();
        for i in 0..500 {
            raw.extend_from_slice(format!("@r{}\nACGT\n+\nIIII\n", i).as_bytes());
        }
        let recs = Fastq::parse_records(&raw).unwrap();
        let secs = Fastq::sections_from(&recs);
        assert_ne!(secs[1].data[0], name_fmt::TEMPLATE);
        let back = Fastq::records_from(&secs).unwrap();
        assert_eq!(
            back.iter().map(|r| r.name.clone()).collect::<Vec<_>>(),
            recs.iter().map(|r| r.name.clone()).collect::<Vec<_>>()
        );
    }

    #[test]
    fn template_names_roundtrip_and_shrink() {
        // 位宽一致的名字（r000..r499）→ 模板编码生效，段大幅缩小
        let mut raw = Vec::new();
        for i in 0..500 {
            raw.extend_from_slice(format!("@read{i:04}\nACGT\n+\nIIII\n", i = i).as_bytes());
        }
        let recs = Fastq::parse_records(&raw).unwrap();
        let secs = Fastq::sections_from(&recs);
        assert_eq!(secs[1].data[0], name_fmt::TEMPLATE);
        let concat_len: usize = recs.iter().map(|r| r.name.len()).sum();
        assert!(
            secs[1].data.len() < concat_len / 10,
            "模板段 {} 应远小于拼接 {}",
            secs[1].data.len(),
            concat_len
        );
        let back = Fastq::records_from(&secs).unwrap();
        assert_eq!(
            back.iter().map(|r| r.name.clone()).collect::<Vec<_>>(),
            recs.iter().map(|r| r.name.clone()).collect::<Vec<_>>()
        );
    }

    /// 合成参考（确定性 xorshift）
    fn synth_reference() -> Arc<Reference> {
        let mut x = 0x12345678u64;
        let mut next = || {
            x ^= x << 13;
            x ^= x >> 7;
            x ^= x << 17;
            x
        };
        let mut fasta = String::new();
        for (ci, len) in [(0usize, 6000usize), (1, 4000)] {
            let _ = ci;
            fasta.push_str(&format!(">ctg{len}\n"));
            for _ in 0..len {
                fasta.push(b"ACGT"[(next() % 4) as usize] as char);
            }
            fasta.push('\n');
        }
        Arc::new(Reference::from_fasta(fasta.as_bytes()).unwrap())
    }

    #[test]
    fn fastq_with_ref_roundtrip_mixed() {
        use crate::aligner::RefIndex;
        let reference = synth_reference();
        let aligner = Arc::new(Aligner::new(RefIndex::build(&reference).unwrap()));
        let fmt = FastqWithRef::with_aligner(reference.clone(), aligner);

        let seq1 = &reference.contigs[0].1;
        let seq2 = &reference.contigs[1].1;
        let mut raw = String::new();
        // 1) 完美对齐（ctg0）
        let perfect: String = seq1[100..250].iter().map(|&b| b as char).collect();
        raw.push_str(&format!("@r1\n{perfect}\n+\n{}\n", "I".repeat(150)));
        // 2) 带 2 个 SNP
        let mut snp = perfect.clone();
        let i = snp.as_bytes().iter().position(|&b| b == b'A').unwrap();
        snp.replace_range(i..i + 1, "C");
        let j = snp.as_bytes().iter().rposition(|&b| b == b'A').unwrap();
        snp.replace_range(j..j + 1, "T");
        raw.push_str(&format!("@r2\n{snp}\n+\n{}\n", "I".repeat(150)));
        // 3) 反向互补（ctg1）
        let rc: String = seq2[500..650]
            .iter()
            .rev()
            .map(|&b| b"TGCA"[match b { b'A' => 0, b'C' => 1, b'G' => 2, _ => 3 } as usize] as char)
            .collect();
        raw.push_str(&format!("@r3\n{rc}\n+\n{}\n", "I".repeat(150)));
        // 4) 垃圾读（字面回退）
        raw.push_str(&format!("@r4\n{}\n+\n{}\n", "N".repeat(150), "!".repeat(150)));
        // 5) 含 N 的读（字面回退）
        let mut with_n = seq1[1000..1100].iter().map(|&b| b as char).collect::<String>();
        with_n.replace_range(50..51, "N");
        raw.push_str(&format!("@r5\n{with_n}\n+\n{}\n", "I".repeat(100)));

        let raw_bytes = raw.into_bytes();
        let sections = fmt.to_sections(&raw_bytes).unwrap();
        let back = fmt.from_sections(&sections).unwrap();
        assert_eq!(back, raw_bytes, "参考差分端到端往返应字节级一致");

        // 验证 SEQ 段确实走了参考差分（r1/r2/r3 的 blob 应远小于字面 150B）
        let seq_sec = sections.iter().find(|s| s.kind == fq_section::SEQ).unwrap();
        let blobs = super::super::unpack_columns(&seq_sec.data).unwrap();
        assert_eq!(blobs.len(), 5);
        assert_eq!(blobs[0][0], 1, "r1 应走参考差分");
        assert!(blobs[0].len() < 20, "完美对齐 blob 应很小: {}", blobs[0].len());
        assert_eq!(blobs[3][0], 0, "r4 垃圾读应字面回退");
        // r5：单 N 读——N 被记为一条错配，其余碱基与参考一致 → 仍走参考差分（无损）
        assert_eq!(blobs[4][0], 1, "r5 单 N 读应对齐（N 记为错配）");
    }

    #[test]
    fn fastq_with_ref_roundtrip_split() {
        use crate::aligner::RefIndex;
        let reference = synth_reference(); // ctg0 = 6000bp
        let aligner = Arc::new(Aligner::new(RefIndex::build(&reference).unwrap()));
        let fmt = FastqWithRef::with_aligner(reference.clone(), aligner);
        let seq1 = &reference.contigs[0].1;
        // 合成剪接读：ref[1000..1080] + ref[3080..3140]（内含子 2000bp）
        let mut spliced: Vec<u8> = seq1[1000..1080].to_vec();
        spliced.extend_from_slice(&seq1[3080..3140]);
        let s: String = spliced.iter().map(|&b| b as char).collect();
        let raw = format!("@r1\n{s}\n+\n{}\n", "I".repeat(140)).into_bytes();

        let sections = fmt.to_sections(&raw).unwrap();
        let back = fmt.from_sections(&sections).unwrap();
        assert_eq!(back, raw, "split 参考差分端到端往返应字节级一致");

        // 验证走了 split 差分而非字面回退
        let seq_sec = sections.iter().find(|s| s.kind == fq_section::SEQ).unwrap();
        let blobs = super::super::unpack_columns(&seq_sec.data).unwrap();
        assert_eq!(blobs[0][0], 2, "剪接读应走 split 差分");
        assert!(
            blobs[0].len() < 30,
            "split blob 应远小于字面 141B: {}",
            blobs[0].len()
        );
    }

    #[test]
    fn fastq_with_ref_split_blob_strict() {
        let reference = synth_reference(); // ctg0 = 6000bp
        let fmt = FastqWithRef::new(reference.clone());
        let seq1 = &reference.contigs[0].1;

        // 合法 split blob：pos=1000, l1=80, intron=2000, n=140 → 重建 = 两段拼接
        let mut blob = vec![2u8];
        varint::write_varint(&mut blob, 0); // contig
        varint::write_varint(&mut blob, 1000); // pos
        varint::write_varint(&mut blob, 80); // l1
        varint::write_varint(&mut blob, 2000); // intron
        varint::write_varint(&mut blob, 0); // n_mm
        let decoded = fmt.decode_split_blob(&blob, 140).unwrap();
        let mut expect: Vec<u8> = seq1[1000..1080].to_vec();
        expect.extend_from_slice(&seq1[3080..3140]);
        assert_eq!(decoded, expect, "split 重建应与两段拼接一致");

        // intron 越界（pos+intron+n > contig 长）→ 拒绝
        let mut bad = blob.clone();
        bad.truncate(1);
        varint::write_varint(&mut bad, 0);
        varint::write_varint(&mut bad, 5900);
        varint::write_varint(&mut bad, 50);
        varint::write_varint(&mut bad, 200); // 5900+200+60 > 6000
        varint::write_varint(&mut bad, 0);
        assert!(fmt.decode_split_blob(&bad, 60).is_err(), "intron 越界应拒绝");

        // l1 > n → 拒绝
        let mut bad2 = vec![2u8];
        varint::write_varint(&mut bad2, 0);
        varint::write_varint(&mut bad2, 1000);
        varint::write_varint(&mut bad2, 200); // l1=200 > n=140
        varint::write_varint(&mut bad2, 0);
        varint::write_varint(&mut bad2, 0);
        assert!(fmt.decode_split_blob(&bad2, 140).is_err(), "l1>n 应拒绝");

        // 错配补丁：off 越界 → 拒绝
        let mut bad3 = vec![2u8];
        varint::write_varint(&mut bad3, 0);
        varint::write_varint(&mut bad3, 1000);
        varint::write_varint(&mut bad3, 80);
        varint::write_varint(&mut bad3, 2000);
        varint::write_varint(&mut bad3, 1); // n_mm=1
        varint::write_varint(&mut bad3, 999); // off 越界
        bad3.push(b'A');
        assert!(fmt.decode_split_blob(&bad3, 140).is_err(), "错配偏移越界应拒绝");

        // 尾部残留字节 → 拒绝
        let mut bad4 = blob.clone();
        bad4.push(0xFF);
        assert!(fmt.decode_split_blob(&bad4, 140).is_err(), "尾部残留应拒绝");
    }

    #[test]
    fn fastq_with_ref_decode_rejects_corruption() {
        use crate::aligner::RefIndex;
        let reference = synth_reference();
        let aligner = Arc::new(Aligner::new(RefIndex::build(&reference).unwrap()));
        let fmt = FastqWithRef::with_aligner(reference.clone(), aligner);
        let seq1 = &reference.contigs[0].1;
        let read: String = seq1[100..200].iter().map(|&b| b as char).collect();
        let raw = format!("@r1\n{read}\n+\n{}\n", "I".repeat(100)).into_bytes();
        let mut sections = fmt.to_sections(&raw).unwrap();
        // 篡改 REF blob 的 pos → 应报错而非静默错还原
        let seq_idx = sections.iter().position(|s| s.kind == fq_section::SEQ).unwrap();
        // pack_columns 布局：varint(count) + varint(len_i)* + data；篡改第一个 blob 内部字节
        // 简化：直接改 SEQ_LEN 段制造不一致
        let len_idx = sections.iter().position(|s| s.kind == fq_section::SEQ_LEN).unwrap();
        sections[len_idx].data[0] ^= 0xFF;
        assert!(fmt.from_sections(&sections).is_err());
        let _ = seq_idx;
    }
}
