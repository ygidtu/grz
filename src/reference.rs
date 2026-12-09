//! 参考基因组（FASTA）加载与索引，用于 ART 式参考差分编码与 gpos 校验。
//!
//! 借鉴 Genozip 的 `SEC_REFERENCE` + 参考差分思想：把比对到参考的序列只存“与参考的错配”，
//! 大幅压缩 BAM/SAM 的 SEQ。参考以 xxh3 摘要绑定到容器，解压时必须提供同一参考。
use crate::error::{GzError, GzResult};

/// 参考基因组：按 @SQ 顺序的 contig 碱基（大写 ASCII）。
#[derive(Debug, Clone, Default)]
pub struct Reference {
    /// (名称, 碱基)
    pub contigs: Vec<(String, Vec<u8>)>,
    /// 名称 -> contig 索引
    index: std::collections::HashMap<String, usize>,
}

impl Reference {
    /// 从 FASTA 字节加载。序列统一转大写；忽略空白行。
    pub fn from_fasta(bytes: &[u8]) -> GzResult<Reference> {
        let text = std::str::from_utf8(bytes)
            .map_err(|e| GzError::Parse { line: 0, message: format!("FASTA 非 UTF-8: {e}") })?;
        let mut contigs: Vec<(String, Vec<u8>)> = Vec::new();
        for line in text.lines() {
            let line = line.trim_end_matches('\r');
            if line.is_empty() {
                continue;
            }
            if let Some(name) = line.strip_prefix('>') {
                // 取第一个空白前的名字（FASTA 约定）
                let name = name.split_whitespace().next().unwrap_or("").to_string();
                contigs.push((name, Vec::new()));
            } else if let Some((_, seq)) = contigs.last_mut() {
                seq.extend(line.bytes().map(|b| b.to_ascii_uppercase()));
            } else {
                return Err(GzError::Parse {
                    line: 0,
                    message: "FASTA 序列出现在任何 '>' 之前".into(),
                });
            }
        }
        let index = contigs.iter().enumerate().map(|(i, (n, _))| (n.clone(), i)).collect();
        Ok(Reference { contigs, index })
    }

    /// 流式 FASTA 解析——与 [`from_fasta`](Self::from_fasta) 语义一致（同样的大写化、
    /// UTF-8 校验、名称截取规则），但逐行读取：峰值内存 ≈ 参考本体，避免
    /// "全量读入 + 解析副本"的 2× 峰值（实测 3.2GB 人类参考：6.4GB → 3.3GB）。
    pub fn from_fasta_read<R: std::io::BufRead>(mut reader: R) -> GzResult<Reference> {
        let mut contigs: Vec<(String, Vec<u8>)> = Vec::new();
        let mut line_buf = String::new();
        loop {
            line_buf.clear();
            let n = reader.read_line(&mut line_buf).map_err(|e| {
                GzError::Io(std::io::Error::new(e.kind(), format!("参考读取: {e}")))
            })?;
            if n == 0 {
                break;
            }
            // read_line 对非 UTF-8 返回 Err；此处再显式校验一次语义与 from_fasta 对齐
            let line = std::str::from_utf8(line_buf.as_bytes()).map_err(|e| {
                GzError::Parse { line: 0, message: format!("FASTA 非 UTF-8: {e}") }
            })?;
            // 与 str::lines() 语义一致：剥掉行尾的 \n 及其前导 \r
            let line = line.strip_suffix('\n').unwrap_or(line);
            let line = line.strip_suffix('\r').unwrap_or(line);
            if line.is_empty() {
                continue;
            }
            if let Some(name) = line.strip_prefix('>') {
                let name = name.split_whitespace().next().unwrap_or("").to_string();
                contigs.push((name, Vec::new()));
            } else if let Some((_, seq)) = contigs.last_mut() {
                seq.extend(line.bytes().map(|b| b.to_ascii_uppercase()));
            } else {
                return Err(GzError::Parse {
                    line: 0,
                    message: "FASTA 序列出现在任何 '>' 之前".into(),
                });
            }
        }
        let index = contigs.iter().enumerate().map(|(i, (n, _))| (n.clone(), i)).collect();
        Ok(Reference { contigs, index })
    }

    pub fn len(&self) -> usize {
        self.contigs.len()
    }
    pub fn is_empty(&self) -> bool {
        self.contigs.is_empty()
    }

    /// 参考内容摘要（名称+长度+碱基），绑定到容器，防止用错参考。
    pub fn digest(&self) -> u64 {
        let mut h = xxhash_rust::xxh3::Xxh3::new();
        for (name, seq) in &self.contigs {
            h.update(name.as_bytes());
            h.update(&[0]);
            h.update(&(seq.len() as u64).to_le_bytes());
            h.update(seq);
            h.update(&[0xff]);
        }
        h.digest()
    }

    pub fn find(&self, name: &str) -> Option<usize> {
        self.index.get(name).copied()
    }

    /// 取 (contig_idx, pos) 处碱基；越界返回 None。
    pub fn base(&self, contig: usize, pos: usize) -> Option<u8> {
        self.contigs.get(contig)?.1.get(pos).copied()
    }

    pub fn contig_len(&self, contig: usize) -> usize {
        self.contigs.get(contig).map(|(_, s)| s.len()).unwrap_or(0)
    }

    /// 重建 FASTA 文本（用于 `--embed-reference` 内嵌）。重建后再 `from_fasta` 得到等价 contigs，
    /// `digest()` 不变（摘要基于名称+长度+碱基，与换行/描述无关）。
    pub fn to_fasta(&self) -> Vec<u8> {
        let mut out = Vec::new();
        for (name, seq) in &self.contigs {
            out.push(b'>');
            out.extend_from_slice(name.as_bytes());
            out.push(b'\n');
            for chunk in seq.chunks(60) {
                out.extend_from_slice(chunk);
                out.push(b'\n');
            }
        }
        out
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    const FA: &[u8] = b">chr1 some desc\nACGTACGTNN\nacgt\n>chr2\nTTTT\n";

    #[test]
    fn load_and_uppercase() {
        let r = Reference::from_fasta(FA).unwrap();
        assert_eq!(r.len(), 2);
        assert_eq!(r.contigs[0].0, "chr1");
        assert_eq!(r.contigs[0].1, b"ACGTACGTNNACGT");
        assert_eq!(r.base(0, 0), Some(b'A'));
        assert_eq!(r.base(0, 11), Some(b'C'));
        assert_eq!(r.base(0, 100), None);
    }

    #[test]
    fn digest_stable_and_sensitive() {
        let a = Reference::from_fasta(FA).unwrap();
        let b = Reference::from_fasta(FA).unwrap();
        assert_eq!(a.digest(), b.digest());
        let c = Reference::from_fasta(b">chr1\nACGTACGTNNACGT\n>chr2\nTTTT\n").unwrap();
        assert_eq!(a.digest(), c.digest()); // 描述行不影响序列
        let d = Reference::from_fasta(b">chr1\nACGTACGTNNACGA\n>chr2\nTTTT\n").unwrap();
        assert_ne!(a.digest(), d.digest());
    }

    #[test]
    fn from_fasta_read_matches_from_fasta() {
        // 流式与全量解析语义一致（含 CRLF、末行无换行、描述行、空行）
        let cases: &[&[u8]] = &[
            b">chr1\nACGTacgt\nNN\n>chr2\nTTTT\n",
            b">chr1 desc\r\nACGT\r\n>chr2\r\nTT\r\n",
            b">chr1\nACGT",           // 末行无换行
            b"\n>chr1\n\nACGT\n\n",   // 空行
        ];
        for case in cases {
            let full = Reference::from_fasta(case).unwrap();
            let streamed =
                Reference::from_fasta_read(std::io::BufReader::new(&case[..])).unwrap();
            assert_eq!(full.digest(), streamed.digest(), "case: {:?}", std::str::from_utf8(case));
            assert_eq!(full.contigs.len(), streamed.contigs.len());
        }
        // 序列出现在 '>' 之前 → 两种路径都报错
        assert!(Reference::from_fasta(b"ACGT\n").is_err());
        assert!(Reference::from_fasta_read(std::io::BufReader::new(&b"ACGT\n"[..])).is_err());
    }
}
