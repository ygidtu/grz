//! SAM 解析器（文本）。字段保留原始文本以便字节级往返；同时提供结构化视图与校验。
use super::{
    pack_columns, split_header_prefix, split_lines, unpack_columns, FormatCodec, SectionData,
    VblockSpan,
};
use crate::container::FORMAT_SAM;
use crate::error::{GzError, GzResult};
use crate::reference::Reference;
use crate::varint;
use std::sync::Arc;

/// CIGAR 操作符索引（对应 "MIDNSHP=X"）。
pub const CIGAR_OPS: &[u8] = b"MIDNSHP=X";

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct CigarOp {
    pub len: u32,
    pub op: u8, // 0..=8
}
impl CigarOp {
    pub fn consumes_query(&self) -> bool {
        matches!(self.op, 0 | 1 | 4 | 7 | 8) // M I S = X
    }
    pub fn consumes_ref(&self) -> bool {
        matches!(self.op, 0 | 2 | 3 | 7 | 8) // M D N = X
    }
}

/// 可选 tag：保留类型字符与原始值文本，保证往返一致。
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct SamTag {
    pub tag: String, // 两字符
    pub ty: char,    // A/i/f/Z/H/B/c/C/s/S/I
    pub value: String,
}

#[derive(Debug, Clone)]
pub struct SamRecord {
    pub qname: String,
    pub flag: u16,
    pub rname: String, // "*" 表示无
    pub pos: i64,      // 1-based（SAM）；0 表示无坐标
    pub mapq: u8,
    pub cigar: Vec<CigarOp>, // 空表示 "*"
    pub rnext: String,
    pub pnext: i64,
    pub tlen: i64,
    pub seq: String,  // "*" 表示无
    pub qual: String, // "*" 表示无；否则 ASCII(Phred+33)
    pub tags: Vec<SamTag>,
}

#[derive(Debug, Clone, Default)]
pub struct SamHeader {
    pub lines: Vec<String>,             // 原始 @ 行
    pub references: Vec<(String, i64)>, // @SQ: SN, LN
}

#[derive(Debug, Clone, Default)]
pub struct SamData {
    pub header: SamHeader,
    pub records: Vec<SamRecord>,
}

fn parse_cigar(s: &str) -> GzResult<Vec<CigarOp>> {
    if s == "*" {
        return Ok(Vec::new());
    }
    let mut ops = Vec::new();
    let bytes = s.as_bytes();
    let mut i = 0usize;
    while i < bytes.len() {
        let start = i;
        while i < bytes.len() && bytes[i].is_ascii_digit() {
            i += 1;
        }
        if start == i {
            return Err(GzError::AlignmentField(format!("CIGAR 缺少长度: {s:?}")));
        }
        let len: u32 = s[start..i]
            .parse()
            .map_err(|_| GzError::AlignmentField(format!("CIGAR 长度非法: {:?}", &s[start..i])))?;
        if len == 0 {
            return Err(GzError::AlignmentField(format!("CIGAR 长度为 0: {s:?}")));
        }
        if i >= bytes.len() {
            return Err(GzError::AlignmentField(format!("CIGAR 缺少操作符: {s:?}")));
        }
        let op = CIGAR_OPS.iter().position(|&c| c == bytes[i]).ok_or_else(|| {
            GzError::AlignmentField(format!("CIGAR 非法操作符 {:?}: {s:?}", bytes[i] as char))
        })? as u8;
        ops.push(CigarOp { len, op });
        i += 1;
    }
    // H 只能出现在首/尾
    for (k, o) in ops.iter().enumerate() {
        if o.op == 5 && k != 0 && k != ops.len() - 1 {
            return Err(GzError::AlignmentField("CIGAR 中 H 只能位于首/尾".into()));
        }
    }
    Ok(ops)
}

fn parse_tags(fields: &[&str], line_no: usize) -> GzResult<Vec<SamTag>> {
    let mut tags = Vec::new();
    for f in fields {
        let mut it = f.splitn(3, ':');
        let tag = it.next().unwrap_or("");
        let ty = it.next().unwrap_or("");
        let value = it.next().unwrap_or("");
        if tag.len() != 2 || ty.len() != 1 {
            return Err(GzError::Parse {
                line: line_no,
                message: format!("非法可选字段格式: {f:?}"),
            });
        }
        let tc = ty.chars().next().unwrap();
        if !"AicCsSiIfZHB".contains(tc) {
            return Err(GzError::Parse {
                line: line_no,
                message: format!("非法 tag 类型 {tc:?} in {f:?}"),
            });
        }
        tags.push(SamTag { tag: tag.to_string(), ty: tc, value: value.to_string() });
    }
    Ok(tags)
}

/// 校验 SEQ/QUAL/CIGAR 一致性。
fn validate(rec: &SamRecord, line_no: usize) -> GzResult<()> {
    if rec.seq != "*" {
        let qsum: u64 = rec.cigar.iter().filter(|o| o.consumes_query()).map(|o| o.len as u64).sum();
        if !rec.cigar.is_empty() && qsum != rec.seq.len() as u64 {
            return Err(GzError::Parse {
                line: line_no,
                message: format!("CIGAR 消费查询碱基数({qsum}) != SEQ 长度({})", rec.seq.len()),
            });
        }
        if rec.qual != "*" && rec.qual.len() != rec.seq.len() {
            return Err(GzError::Parse {
                line: line_no,
                message: format!("QUAL 长度({}) != SEQ 长度({})", rec.qual.len(), rec.seq.len()),
            });
        }
    }
    if rec.pos < 0 {
        return Err(GzError::Parse { line: line_no, message: "POS 不能为负".into() });
    }
    Ok(())
}

fn parse_i64(s: &str, field: &str, line_no: usize) -> GzResult<i64> {
    s.parse::<i64>()
        .map_err(|_| GzError::Parse {
            line: line_no, message: format!("{field} 非法整数: {s:?}")
        })
}

/// 解析单条 SAM 对齐行。
pub fn parse_sam_line(line: &str, line_no: usize) -> GzResult<SamRecord> {
    let f: Vec<&str> = line.split('\t').collect();
    if f.len() < 11 {
        return Err(GzError::Parse {
            line: line_no,
            message: format!("对齐行字段不足: 期望 >=11, 实际 {}", f.len()),
        });
    }
    let flag = parse_i64(f[1], "FLAG", line_no)? as u32;
    if flag > 0xFFFF {
        return Err(GzError::Parse {
            line: line_no, message: format!("FLAG 超出 16 位: {flag}")
        });
    }
    let mapq = parse_i64(f[4], "MAPQ", line_no)?;
    if !(0..=255).contains(&mapq) {
        return Err(GzError::Parse {
            line: line_no,
            message: format!("MAPQ 超出 [0,255]: {mapq}"),
        });
    }
    let rec = SamRecord {
        qname: f[0].to_string(),
        flag: flag as u16,
        rname: f[2].to_string(),
        pos: parse_i64(f[3], "POS", line_no)?,
        mapq: mapq as u8,
        cigar: parse_cigar(f[5])?,
        rnext: f[6].to_string(),
        pnext: parse_i64(f[7], "PNEXT", line_no)?,
        tlen: parse_i64(f[8], "TLEN", line_no)?,
        seq: f[9].to_string(),
        qual: f[10].to_string(),
        tags: parse_tags(&f[11..], line_no)?,
    };
    validate(&rec, line_no)?;
    Ok(rec)
}

/// 从字节解析整个 SAM 文件。
pub fn parse_sam(raw: &[u8]) -> GzResult<SamData> {
    let text = std::str::from_utf8(raw)
        .map_err(|e| GzError::Parse { line: 0, message: format!("非 UTF-8: {e}") })?;
    let mut header = SamHeader::default();
    let mut records = Vec::new();
    let mut line_no = 0usize;
    for line in text.split('\n') {
        line_no += 1;
        if line.is_empty() {
            continue;
        }
        if line.starts_with('@') {
            header.lines.push(line.to_string());
            if line.starts_with("@SQ") {
                let mut sn = String::new();
                let mut ln = 0i64;
                for kv in line.split('\t').skip(1) {
                    if let Some(v) = kv.strip_prefix("SN:") {
                        sn = v.to_string();
                    } else if let Some(v) = kv.strip_prefix("LN:") {
                        ln = v.parse().unwrap_or(0);
                    }
                }
                header.references.push((sn, ln));
            }
            continue;
        }
        records.push(parse_sam_line(line, line_no)?);
    }
    Ok(SamData { header, records })
}

fn cigar_to_string(cigar: &[CigarOp]) -> String {
    if cigar.is_empty() {
        return "*".to_string();
    }
    let mut s = String::new();
    for o in cigar {
        s.push_str(&o.len.to_string());
        s.push(CIGAR_OPS[o.op as usize] as char);
    }
    s
}

/// 序列化为 SAM 文本字节。
pub fn sam_to_bytes(d: &SamData) -> Vec<u8> {
    let mut out = Vec::new();
    for l in &d.header.lines {
        out.extend_from_slice(l.as_bytes());
        out.push(b'\n');
    }
    for r in &d.records {
        out.extend_from_slice(r.qname.as_bytes());
        out.push(b'\t');
        out.extend_from_slice(r.flag.to_string().as_bytes());
        out.push(b'\t');
        out.extend_from_slice(r.rname.as_bytes());
        out.push(b'\t');
        out.extend_from_slice(r.pos.to_string().as_bytes());
        out.push(b'\t');
        out.extend_from_slice(r.mapq.to_string().as_bytes());
        out.push(b'\t');
        out.extend_from_slice(cigar_to_string(&r.cigar).as_bytes());
        out.push(b'\t');
        out.extend_from_slice(r.rnext.as_bytes());
        out.push(b'\t');
        out.extend_from_slice(r.pnext.to_string().as_bytes());
        out.push(b'\t');
        out.extend_from_slice(r.tlen.to_string().as_bytes());
        out.push(b'\t');
        out.extend_from_slice(r.seq.as_bytes());
        out.push(b'\t');
        out.extend_from_slice(r.qual.as_bytes());
        for t in &r.tags {
            out.push(b'\t');
            out.extend_from_slice(t.tag.as_bytes());
            out.push(b':');
            let mut tb = [0u8; 4];
            out.extend_from_slice(t.ty.encode_utf8(&mut tb).as_bytes());
            out.push(b':');
            out.extend_from_slice(t.value.as_bytes());
        }
        out.push(b'\n');
    }
    out
}

// ------------------------- 容器接入：FormatCodec -------------------------

pub mod sam_section {
    pub const HEADER: u8 = 30;
    pub const QNAME: u8 = 31;
    pub const FLAG: u8 = 32;
    pub const RNAME: u8 = 33;
    pub const POS: u8 = 34;
    pub const MAPQ: u8 = 35;
    pub const CIGAR: u8 = 36;
    pub const RNEXT: u8 = 37;
    pub const PNEXT: u8 = 38;
    pub const TLEN: u8 = 39;
    pub const SEQ: u8 = 40;
    pub const QUAL: u8 = 41;
    pub const TAGS: u8 = 42;
}

pub struct Sam;

impl FormatCodec for Sam {
    fn format_id(&self) -> u8 {
        FORMAT_SAM
    }
    fn name(&self) -> &'static str {
        "SAM"
    }
    fn scan_vblock(&self, buf: &[u8], max_bytes: usize, final_chunk: bool) -> GzResult<VblockSpan> {
        Ok(super::scan_text_vblock(buf, max_bytes, final_chunk))
    }

    fn to_sections(&self, raw: &[u8]) -> GzResult<Vec<SectionData>> {
        let (hdr, rest) = split_header_prefix(raw, |l| l.starts_with(b"@"));
        let mut secs = Vec::new();
        if !hdr.is_empty() {
            secs.push(SectionData { kind: sam_section::HEADER, data: hdr.to_vec() });
        }
        let lines = split_lines(rest);
        let kinds = [
            sam_section::QNAME,
            sam_section::FLAG,
            sam_section::RNAME,
            sam_section::POS,
            sam_section::MAPQ,
            sam_section::CIGAR,
            sam_section::RNEXT,
            sam_section::PNEXT,
            sam_section::TLEN,
            sam_section::SEQ,
            sam_section::QUAL,
        ];
        let mut cols: Vec<Vec<&[u8]>> = vec![Vec::new(); 11];
        let mut tags_joined: Vec<Vec<u8>> = Vec::new();
        for line in &lines {
            let f: Vec<&[u8]> = line.split(|&b| b == b'\t').collect();
            #[expect(clippy::needless_range_loop, reason = "同时按 c 索引 cols 与 f")]
            for c in 0..11 {
                cols[c].push(f.get(c).copied().unwrap_or(b""));
            }
            tags_joined.push(if f.len() > 11 { join_bytes(&f[11..], b'\t') } else { Vec::new() });
        }
        for c in 0..11 {
            secs.push(SectionData { kind: kinds[c], data: pack_columns(&cols[c]) });
        }
        let trefs: Vec<&[u8]> = tags_joined.iter().map(|s| s.as_slice()).collect();
        secs.push(SectionData { kind: sam_section::TAGS, data: pack_columns(&trefs) });
        Ok(secs)
    }

    fn from_sections(&self, sections: &[SectionData]) -> GzResult<Vec<u8>> {
        let get = |kind: u8| -> &[u8] {
            sections.iter().find(|s| s.kind == kind).map(|s| s.data.as_slice()).unwrap_or(&[])
        };
        let mut out = Vec::new();
        if let Some(h) = sections.iter().find(|s| s.kind == sam_section::HEADER) {
            out.extend_from_slice(&h.data);
        }
        let qname = unpack_columns(get(sam_section::QNAME))?;
        let n = qname.len();
        let cols = [
            unpack_columns(get(sam_section::FLAG))?,
            unpack_columns(get(sam_section::RNAME))?,
            unpack_columns(get(sam_section::POS))?,
            unpack_columns(get(sam_section::MAPQ))?,
            unpack_columns(get(sam_section::CIGAR))?,
            unpack_columns(get(sam_section::RNEXT))?,
            unpack_columns(get(sam_section::PNEXT))?,
            unpack_columns(get(sam_section::TLEN))?,
            unpack_columns(get(sam_section::SEQ))?,
            unpack_columns(get(sam_section::QUAL))?,
            unpack_columns(get(sam_section::TAGS))?,
        ];
        for i in 0..n {
            let mut fields: Vec<&[u8]> = vec![
                &qname[i],
                &cols[0][i],
                &cols[1][i],
                &cols[2][i],
                &cols[3][i],
                &cols[4][i],
                &cols[5][i],
                &cols[6][i],
                &cols[7][i],
                &cols[8][i],
                &cols[9][i],
            ];
            if !cols[10][i].is_empty() {
                fields.extend(cols[10][i].split(|&b| b == b'\t'));
            }
            out.extend_from_slice(&join_bytes(&fields, b'\t'));
            out.push(b'\n');
        }
        Ok(out)
    }
}

/// 用给定分隔符连接字节切片。
fn join_bytes(parts: &[&[u8]], sep: u8) -> Vec<u8> {
    let mut out = Vec::new();
    for (i, p) in parts.iter().enumerate() {
        if i > 0 {
            out.push(sep);
        }
        out.extend_from_slice(p);
    }
    out
}

/// 并行解析 SAM：按行边界切块，rayon 并行解析各块，按序合并（结果与串行一致）。
pub fn parse_sam_parallel(raw: &[u8], block_bytes: usize) -> GzResult<SamData> {
    use rayon::prelude::*;
    let ranges = super::split_at_newlines(raw, block_bytes);
    let parts: Vec<GzResult<SamData>> =
        ranges.par_iter().map(|(s, e)| parse_sam(&raw[*s..*e])).collect();
    let mut header = SamHeader::default();
    let mut records = Vec::new();
    for (idx, p) in parts.into_iter().enumerate() {
        let d = p?;
        if idx == 0 {
            header = d.header;
        }
        records.extend(d.records);
    }
    Ok(SamData { header, records })
}

// ------------------------- SAM ART 参考差分编码 -------------------------

/// 期望碱基哨兵：该读位置不对齐参考（插入/软剪），必须显式存储。
const SAM_EXP_SENT: u8 = 0xFF;

/// 计算一条 SAM 记录每个查询碱基对应的“参考期望值”。
/// 未比对（RNAME=* 或 POS<=0）或参考缺该 contig → None（回退字面存储）。
fn sam_expected(rec: &SamRecord, reference: &Reference) -> Option<Vec<u8>> {
    if rec.rname == "*" || rec.pos <= 0 {
        return None;
    }
    let contig = reference.find(&rec.rname)?;
    let qlen: usize = rec.cigar.iter().filter(|o| o.consumes_query()).map(|o| o.len as usize).sum();
    let mut expected = vec![SAM_EXP_SENT; qlen];
    let mut ref_pos = rec.pos - 1; // SAM POS 为 1-based → 参考 0-based
    let mut ri = 0usize;
    for o in &rec.cigar {
        match o.op {
            0 | 7 | 8 => {
                for _ in 0..o.len {
                    if ri < expected.len() {
                        expected[ri] = if ref_pos >= 0 {
                            reference.base(contig, ref_pos as usize).unwrap_or(SAM_EXP_SENT)
                        } else {
                            SAM_EXP_SENT
                        };
                        ri += 1;
                    }
                    ref_pos += 1;
                }
            }
            1 | 4 => {
                for _ in 0..o.len {
                    if ri < expected.len() {
                        expected[ri] = SAM_EXP_SENT;
                        ri += 1;
                    }
                }
            }
            2 | 3 => {
                ref_pos += o.len as i64;
            }
            _ => {}
        }
    }
    Some(expected)
}

/// 把一条记录的 SEQ 编码为 ART 差分（mode=1）或字面（mode=0）。
fn encode_sam_seq_art(rec: &SamRecord, reference: &Reference) -> Vec<u8> {
    let seqb = rec.seq.as_bytes();
    if rec.seq != "*" {
        if let Some(exp) = sam_expected(rec, reference).filter(|e| e.len() == seqb.len()) {
            let mut out = vec![1u8];
            varint::write_varint(&mut out, seqb.len() as u64);
            let mis: Vec<(usize, u8)> =
                (0..seqb.len()).filter(|&i| seqb[i] != exp[i]).map(|i| (i, seqb[i])).collect();
            varint::write_varint(&mut out, mis.len() as u64);
            for (i, b) in mis {
                varint::write_varint(&mut out, i as u64);
                out.push(b);
            }
            return out;
        }
    }
    let mut out = vec![0u8];
    varint::write_varint(&mut out, seqb.len() as u64);
    out.extend_from_slice(seqb);
    out
}

/// 从 ART 差分还原 SEQ 文本（mode=1 需参考；mode=0 直接取字面）。
fn decode_sam_seq_art(
    blob: &[u8],
    rname: &[u8],
    pos: i64,
    cigar: &[CigarOp],
    reference: &Reference,
) -> GzResult<Vec<u8>> {
    if blob.is_empty() {
        return Err(GzError::Binary("SAM SEQ ART 数据为空".into()));
    }
    let mut p = 0usize;
    let mode = blob[p];
    p += 1;
    let len = varint::read_varint(blob, &mut p)? as usize;
    if mode == 0 {
        if p + len > blob.len() {
            return Err(GzError::Binary("SAM SEQ 字面数据越界".into()));
        }
        Ok(blob[p..p + len].to_vec())
    } else {
        let nmis = varint::read_varint(blob, &mut p)? as usize;
        let rec = SamRecord {
            qname: String::new(),
            flag: 0,
            rname: String::from_utf8_lossy(rname).to_string(),
            pos,
            mapq: 0,
            cigar: cigar.to_vec(),
            rnext: String::new(),
            pnext: 0,
            tlen: 0,
            seq: String::new(),
            qual: String::new(),
            tags: Vec::new(),
        };
        let mut seq = sam_expected(&rec, reference)
            .ok_or(GzError::Binary("SAM ART 解码缺少可用参考".into()))?;
        if seq.len() != len {
            return Err(GzError::Binary("SAM ART 期望长度与 SEQ 长度不符".into()));
        }
        for _ in 0..nmis {
            let idx = varint::read_varint(blob, &mut p)? as usize;
            let b = *blob.get(p).ok_or(GzError::Binary("SAM SEQ 错配碱基越界".into()))?;
            p += 1;
            if idx >= len {
                return Err(GzError::Binary("SAM SEQ 错配索引越界".into()));
            }
            seq[idx] = b;
        }
        Ok(seq)
    }
}

/// 参考感知的 SAM 编解码器（ART 式 SEQ 差分）。
pub struct SamWithRef {
    reference: Arc<Reference>,
}
impl SamWithRef {
    pub fn new(reference: Arc<Reference>) -> Self {
        SamWithRef { reference }
    }
}

impl FormatCodec for SamWithRef {
    fn format_id(&self) -> u8 {
        FORMAT_SAM
    }
    fn name(&self) -> &'static str {
        "SAM(ART)"
    }
    fn scan_vblock(&self, buf: &[u8], max_bytes: usize, final_chunk: bool) -> GzResult<VblockSpan> {
        Sam.scan_vblock(buf, max_bytes, final_chunk)
    }
    fn to_sections(&self, raw: &[u8]) -> GzResult<Vec<SectionData>> {
        let mut secs = Sam.to_sections(raw)?;
        let d = parse_sam(raw)?;
        let art: Vec<Vec<u8>> =
            d.records.iter().map(|r| encode_sam_seq_art(r, &self.reference)).collect();
        let refs: Vec<&[u8]> = art.iter().map(|v| v.as_slice()).collect();
        for s in secs.iter_mut() {
            if s.kind == sam_section::SEQ {
                s.data = pack_columns(&refs);
            }
        }
        Ok(secs)
    }
    fn from_sections(&self, sections: &[SectionData]) -> GzResult<Vec<u8>> {
        let get = |kind: u8| -> &[u8] {
            sections.iter().find(|s| s.kind == kind).map(|s| s.data.as_slice()).unwrap_or(&[])
        };
        let mut out = Vec::new();
        if let Some(h) = sections.iter().find(|s| s.kind == sam_section::HEADER) {
            out.extend_from_slice(&h.data);
        }
        let qname = unpack_columns(get(sam_section::QNAME))?;
        let n = qname.len();
        let flag = unpack_columns(get(sam_section::FLAG))?;
        let rname = unpack_columns(get(sam_section::RNAME))?;
        let pos = unpack_columns(get(sam_section::POS))?;
        let mapq = unpack_columns(get(sam_section::MAPQ))?;
        let cigar = unpack_columns(get(sam_section::CIGAR))?;
        let rnext = unpack_columns(get(sam_section::RNEXT))?;
        let pnext = unpack_columns(get(sam_section::PNEXT))?;
        let tlen = unpack_columns(get(sam_section::TLEN))?;
        let seq_art = unpack_columns(get(sam_section::SEQ))?;
        let qual = unpack_columns(get(sam_section::QUAL))?;
        let tags = unpack_columns(get(sam_section::TAGS))?;
        for i in 0..n {
            let pos_v = parse_i64(std::str::from_utf8(&pos[i]).unwrap_or("0"), "POS", i)?;
            let cig = parse_cigar(std::str::from_utf8(&cigar[i]).unwrap_or("*"))?;
            let seq = decode_sam_seq_art(&seq_art[i], &rname[i], pos_v, &cig, &self.reference)?;
            let mut fields: Vec<&[u8]> = vec![
                &qname[i], &flag[i], &rname[i], &pos[i], &mapq[i], &cigar[i], &rnext[i], &pnext[i],
                &tlen[i], &seq, &qual[i],
            ];
            if !tags[i].is_empty() {
                fields.extend(tags[i].split(|&b| b == b'\t'));
            }
            out.extend_from_slice(&join_bytes(&fields, b'\t'));
            out.push(b'\n');
        }
        Ok(out)
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    const SAMPLE: &str = "\
@HD	VN:1.6	SO:coordinate
@SQ	SN:chr1	LN:1000
r1	99	chr1	100	60	5M	=	200	105	ACGTA	IIIII	NM:i:0	MD:Z:5
r2	0	*	0	0	*	*	0	0	AC	!!
";

    #[test]
    fn parse_header_and_records() {
        let d = parse_sam(SAMPLE.as_bytes()).unwrap();
        assert_eq!(d.header.lines.len(), 2);
        assert_eq!(d.header.references, vec![("chr1".to_string(), 1000)]);
        assert_eq!(d.records.len(), 2);
        assert_eq!(d.records[0].cigar, vec![CigarOp { len: 5, op: 0 }]);
        assert_eq!(d.records[0].tags.len(), 2);
        assert_eq!(d.records[1].rname, "*");
    }

    #[test]
    fn cigar_seq_length_mismatch_errors() {
        let bad = "r1\t0\tchr1\t1\t60\t10M\t*\t0\t0\tACGT\tIIII\n";
        assert!(parse_sam(bad.as_bytes()).is_err());
    }

    #[test]
    fn qual_seq_length_mismatch_errors() {
        let bad = "r1\t0\tchr1\t1\t60\t4M\t*\t0\t0\tACGT\tIII\n";
        assert!(parse_sam(bad.as_bytes()).is_err());
    }

    #[test]
    fn illegal_cigar_op_errors() {
        let bad = "r1\t0\tchr1\t1\t60\t4Q\t*\t0\t0\tACGT\tIIII\n";
        assert!(parse_sam(bad.as_bytes()).is_err());
    }

    #[test]
    fn roundtrip_bytes() {
        let d = parse_sam(SAMPLE.as_bytes()).unwrap();
        assert_eq!(sam_to_bytes(&d), SAMPLE.as_bytes());
    }
}
