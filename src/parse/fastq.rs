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
        let qnames: Vec<&[u8]> = records.iter().map(|r| r.name.as_slice()).collect();
        let seqs: Vec<&[u8]> = records.iter().map(|r| r.seq.as_slice()).collect();
        let quals: Vec<&[u8]> = records.iter().map(|r| r.qual.as_slice()).collect();

        let qname_lens: Vec<usize> = qnames.iter().map(|s| s.len()).collect();
        let seq_lens: Vec<usize> = seqs.iter().map(|s| s.len()).collect();

        vec![
            SectionData { kind: fq_section::QNAME_LEN, data: varint::pack_lengths(&qname_lens) },
            SectionData { kind: fq_section::QNAME, data: Self::concat(&qnames) },
            SectionData { kind: fq_section::SEQ_LEN, data: varint::pack_lengths(&seq_lens) },
            SectionData { kind: fq_section::SEQ, data: Self::concat(&seqs) },
            SectionData { kind: fq_section::QUAL, data: Self::concat(&quals) },
        ]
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
        let qname_buf = get(fq_section::QNAME)?;
        let seq_buf = get(fq_section::SEQ)?;
        let qual_buf = get(fq_section::QUAL)?;

        if qname_lens.len() != seq_lens.len() {
            return Err(GzError::InvalidFile("QNAME/SEQ 记录数不一致".into()));
        }

        let mut records = Vec::with_capacity(qname_lens.len());
        let (mut qp, mut sp, mut qlp) = (0usize, 0usize, 0usize);
        for i in 0..qname_lens.len() {
            let ql = qname_lens[i];
            let sl = seq_lens[i];
            if qp + ql > qname_buf.len() || sp + sl > seq_buf.len() || qlp + sl > qual_buf.len() {
                return Err(GzError::InvalidFile("section 数据越界（疑似损坏）".into()));
            }
            records.push(FastqRecord {
                name: qname_buf[qp..qp + ql].to_vec(),
                seq: seq_buf[sp..sp + sl].to_vec(),
                qual: qual_buf[qlp..qlp + sl].to_vec(),
            });
            qp += ql;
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
}
