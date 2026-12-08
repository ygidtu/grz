//! FASTQ 解析与列式转置（MVP 首选格式）。
//!
//! 约定（教学简化）：
//! - 记录严格为 4 行：`@name` / `seq` / `+` / `qual`，行分隔符为 `\n`（LF）。
//! - 要求 seq 与 qual 等长；`+` 行内容被忽略（仅校验存在）。
//! - 序列化时输出规范化的 4 行并以 `\n` 结尾，因此对“规范 FASTQ”可字节级往返。
use super::{fq_section, FormatCodec, SectionData};
use crate::error::{GzError, GzResult};
use crate::varint;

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
}

/// 把一批名字按"数字段/字母段"交替切成 token 列做模板编码。
///
/// 原理：测序仪产生的名字高度结构化（公共前缀 + 位宽固定的数字段），列式拆分后
/// 常量列只存一份、数字列只存首值 + 相邻差分（zigzag varint），典型缩减 >95%。
///
/// 编码失败（token 结构不一致 / 数字位宽不齐 / 字母列不唯一）返回 `None`，调用方回退 legacy。
fn encode_names_template(names: &[&[u8]]) -> Option<Vec<u8>> {
    if names.is_empty() || names[0].is_empty() {
        return None;
    }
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

impl Fastq {
    /// 把一批名字编码为 QNAME 段数据：模板编码与 legacy 择优（都带 flag 前缀）。
    pub(crate) fn encode_qname_section(records: &[FastqRecord]) -> Vec<u8> {
        // 纯拼接（与 codec_version 1 的旧格式完全一致，无 flag 开销）
        let qnames: Vec<&[u8]> = records.iter().map(|r| r.name.as_slice()).collect();
        let concat = Fastq::concat(&qnames);
        if let Some(t) = encode_names_template(&qnames) {
            if t.len() < concat.len() {
                return t;
            }
        }
        concat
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
        Ok(Fastq::serialize(&Fastq::records_from(sections)?))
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

#[cfg(test)]
mod tests {
    use super::*;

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
}
