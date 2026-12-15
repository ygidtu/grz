//! VCF 解析器（标准 VCF 4.2/4.3 常见字段）。
//!
//! 设计：字段以**原始字符串**保存，保证容器往返字节级一致；genotype 另提供结构化视图供 PBWT 使用。
use super::{
    pack_columns, split_header_prefix, split_lines, unpack_columns_flat, FormatCodec, SectionData,
    VblockSpan,
};
use crate::container::FORMAT_VCF;
use crate::error::{GzError, GzResult};

/// 单个等位基因：缺失 `.` 或索引（0=REF, 1..=ALT）。
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Allele {
    Missing,
    Idx(u16),
}

/// 一个样本的基因型。`phased=true` 表示 `|` 分隔（phase 已知）。
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct Genotype {
    pub alleles: Vec<Allele>,
    pub phased: bool,
}

/// VCF 头部。
#[derive(Debug, Clone, Default)]
pub struct VcfHeader {
    /// 所有 `##` 元信息行（不含换行）。
    pub meta: Vec<String>,
    /// `#CHROM POS ID REF ALT QUAL FILTER INFO [FORMAT] [SAMPLE...]` 拆分后的列名。
    pub columns: Vec<String>,
    /// 样本名（FORMAT 之后的列）。
    pub samples: Vec<String>,
}

/// 一条 VCF 变体记录（字段保留原始文本）。
#[derive(Debug, Clone)]
pub struct VcfRecord {
    pub chrom: String,
    pub pos: String, // 原始文本（便于字节级往返）
    pub id: String,
    pub ref_allele: String,
    pub alt: String, // 逗号分隔的原始 ALT
    pub qual: String,
    pub filter: String,
    pub info: String,
    pub format: String,       // 可能为空（无 FORMAT/样本列）
    pub samples: Vec<String>, // 每个样本一列（冒号分隔的原始文本）
}

#[derive(Debug, Clone, Default)]
pub struct VcfData {
    pub header: VcfHeader,
    pub records: Vec<VcfRecord>,
}

impl VcfRecord {
    /// 解析 ALT 列表（`.` 表示无 ALT，返回空）。
    pub fn alt_alleles(&self) -> Vec<&str> {
        if self.alt == "." {
            Vec::new()
        } else {
            self.alt.split(',').collect()
        }
    }
    /// 该记录位点的等位基因总数（REF + ALT）。
    pub fn n_alleles(&self) -> usize {
        1 + self.alt_alleles().len()
    }
    /// 取某样本的 GT 字段（按 FORMAT 中 GT 的位置）。
    pub fn genotype(&self, sample_i: usize) -> GzResult<Option<Genotype>> {
        if self.format.is_empty() || sample_i >= self.samples.len() {
            return Ok(None);
        }
        let fmt_keys: Vec<&str> = self.format.split(':').collect();
        let gt_pos = fmt_keys.iter().position(|k| *k == "GT");
        let gt_pos = match gt_pos {
            Some(p) => p,
            None => return Ok(None), // 该记录无 GT
        };
        let fields: Vec<&str> = self.samples[sample_i].split(':').collect();
        let gt = fields.get(gt_pos).ok_or_else(|| {
            GzError::Genotype(format!(
                "样本 {sample_i} 字段数({}) 少于 FORMAT({})",
                fields.len(),
                fmt_keys.len()
            ))
        })?;
        Ok(Some(parse_gt(gt)?))
    }
}

/// 解析单个 GT 字符串，如 `0/1`、`1|0`、`./.`、`.`、`0/1/2`。
pub fn parse_gt(s: &str) -> GzResult<Genotype> {
    if s.is_empty() {
        return Err(GzError::Genotype("空的 GT 字段".into()));
    }
    let phased = s.contains('|');
    let sep = if phased { '|' } else { '/' };
    let mut alleles = Vec::new();
    for tok in s.split(sep) {
        if tok == "." {
            alleles.push(Allele::Missing);
        } else {
            let v: u16 = tok
                .parse()
                .map_err(|_| GzError::Genotype(format!("非法等位基因标记: {tok:?} (GT={s:?})")))?;
            alleles.push(Allele::Idx(v));
        }
    }
    if alleles.is_empty() {
        return Err(GzError::Genotype(format!("GT 无等位基因: {s:?}")));
    }
    Ok(Genotype { alleles, phased })
}

/// 从字节解析整个 VCF 文件。
pub fn parse_vcf(raw: &[u8]) -> GzResult<VcfData> {
    let text = std::str::from_utf8(raw)
        .map_err(|e| GzError::Parse { line: 0, message: format!("非 UTF-8: {e}") })?;
    let mut header = VcfHeader::default();
    let mut records = Vec::new();
    let mut line_no = 0usize;
    #[expect(clippy::explicit_counter_loop, reason = "line_no 用于解析错误定位")]
    for line in text.split('\n') {
        line_no += 1;
        if line.is_empty() {
            continue;
        }
        if line.starts_with("##") {
            header.meta.push(line.to_string());
            continue;
        }
        if line.starts_with("#CHROM") {
            header.columns =
                line.trim_start_matches('#').split('\t').map(|s| s.to_string()).collect();
            // 样本列：固定 8 列（无 FORMAT）或 9+ 列（含 FORMAT + 样本）
            if header.columns.len() > 9 {
                header.samples = header.columns[9..].to_vec();
            }
            continue;
        }
        if line.starts_with('#') {
            continue; // 其他注释
        }
        let f: Vec<&str> = line.split('\t').collect();
        if f.len() < 8 {
            return Err(GzError::Parse {
                line: line_no,
                message: format!("变体行字段不足: 期望 >=8, 实际 {}", f.len()),
            });
        }
        let has_format = f.len() > 8;
        let format = if has_format { f[8].to_string() } else { String::new() };
        let samples: Vec<String> =
            if f.len() > 9 { f[9..].iter().map(|s| s.to_string()).collect() } else { Vec::new() };
        records.push(VcfRecord {
            chrom: f[0].to_string(),
            pos: f[1].to_string(),
            id: f[2].to_string(),
            ref_allele: f[3].to_string(),
            alt: f[4].to_string(),
            qual: f[5].to_string(),
            filter: f[6].to_string(),
            info: f[7].to_string(),
            format,
            samples,
        });
    }
    Ok(VcfData { header, records })
}

/// 序列化为 VCF 文本字节（与解析输入字节一致，前提是输入规范）。
pub fn vcf_to_bytes(v: &VcfData) -> Vec<u8> {
    let mut out = Vec::new();
    for m in &v.header.meta {
        out.extend_from_slice(m.as_bytes());
        out.push(b'\n');
    }
    if !v.header.columns.is_empty() {
        out.push(b'#');
        out.extend_from_slice(v.header.columns.join("\t").as_bytes());
        out.push(b'\n');
    }
    for r in &v.records {
        out.extend_from_slice(r.chrom.as_bytes());
        out.push(b'\t');
        out.extend_from_slice(r.pos.as_bytes());
        out.push(b'\t');
        out.extend_from_slice(r.id.as_bytes());
        out.push(b'\t');
        out.extend_from_slice(r.ref_allele.as_bytes());
        out.push(b'\t');
        out.extend_from_slice(r.alt.as_bytes());
        out.push(b'\t');
        out.extend_from_slice(r.qual.as_bytes());
        out.push(b'\t');
        out.extend_from_slice(r.filter.as_bytes());
        out.push(b'\t');
        out.extend_from_slice(r.info.as_bytes());
        if !r.format.is_empty() || !r.samples.is_empty() {
            out.push(b'\t');
            out.extend_from_slice(r.format.as_bytes());
            for s in &r.samples {
                out.push(b'\t');
                out.extend_from_slice(s.as_bytes());
            }
        }
        out.push(b'\n');
    }
    out
}

// ------------------------- 容器接入：FormatCodec -------------------------

/// VCF 段类型。
pub mod vcf_section {
    pub const HEADER: u8 = 10;
    pub const CHROM: u8 = 11;
    pub const POS: u8 = 12;
    pub const ID: u8 = 13;
    pub const REF: u8 = 14;
    pub const ALT: u8 = 15;
    pub const QUAL: u8 = 16;
    pub const FILTER: u8 = 17;
    pub const INFO: u8 = 18;
    pub const FORMAT: u8 = 19;
    pub const SAMPLES: u8 = 20;
    /// POS 段（差值数值变体）：`varint(n) + zigzag(pos[0]) + zigzag(pos[i]−pos[i−1])×(n−1)`。
    /// POS 是数值列，十进制文本直存（kind 12）对连续/平滑坐标序浪费大（bp_1m 实测
    /// 文本+lzma 259K vs 差值编码 ~3K）。与 kind 12 互斥出现、按存在与否分派；
    /// 老文件只有 kind 12，非数值 POS（畸形行）回退 kind 12。
    pub const POS_DELTA: u8 = 21;
}

/// VCF POS 列差值数值编码（见 [`vcf_section::POS_DELTA`]）。
/// 任一值非数值 / 超 i64 / 十进制 round-trip 不一致（前导零 "007" 等）→ None，调用方回退文本列。
fn pack_pos_delta(cols: &[&[u8]]) -> Option<Vec<u8>> {
    let n = cols.len();
    if n == 0 {
        return None;
    }
    let mut vals: Vec<u64> = Vec::with_capacity(n);
    for c in cols {
        let s = std::str::from_utf8(c).ok()?;
        let v: u64 = s.parse().ok()?;
        if v > i64::MAX as u64 {
            return None;
        }
        // 十进制 round-trip 校验：编码后还原必须逐字节等于原文（防前导零等有损情形）
        if v.to_string().as_bytes() != *c {
            return None;
        }
        vals.push(v);
    }
    let mut out = Vec::with_capacity(n + 16);
    crate::varint::write_varint(&mut out, n as u64);
    crate::varint::write_zigzag(&mut out, vals[0] as i64);
    for i in 1..n {
        // 两值均 ∈ [0, i64::MAX]，差 ∈ [−i64::MAX, i64::MAX]，i64 不溢出
        let d = vals[i] as i64 - vals[i - 1] as i64;
        crate::varint::write_zigzag(&mut out, d);
    }
    Some(out)
}

/// [`pack_pos_delta`] 的逆：还原十进制文本列（与文本编码输出逐字节一致）。
/// POS 差值段还原为 u64 序列（溢出/负值校验同旧版；十进制文本在行拼装时
/// 即时写出，不再逐行物化 String/Vec——R4 分配风暴治理的一部分）。
fn unpack_pos_values(data: &[u8]) -> GzResult<Vec<u64>> {
    let mut p = 0usize;
    let n = crate::varint::read_varint(data, &mut p)? as usize;
    let mut out: Vec<u64> = Vec::with_capacity(n.min(1 << 20));
    let mut prev: i64 = 0;
    for i in 0..n {
        let d = crate::varint::read_zigzag(data, &mut p)?;
        prev = if i == 0 {
            d
        } else {
            prev
                .checked_add(d)
                .ok_or_else(|| GzError::InvalidFile("VCF POS 差值累加溢出".into()))?
        };
        if prev < 0 {
            return Err(GzError::InvalidFile("VCF POS 还原出负值".into()));
        }
        out.push(prev as u64);
    }
    Ok(out)
}

/// u64 → 十进制写入 `buf`（右对齐尾部），返回切片。等价 `u64::to_string()`。
fn write_u64_dec(buf: &mut [u8; 20], v: u64) -> &[u8] {
    let mut i = buf.len();
    let mut v = v;
    loop {
        i -= 1;
        buf[i] = b'0' + (v % 10) as u8;
        v /= 10;
        if v == 0 {
            break;
        }
    }
    &buf[i..]
}

pub struct Vcf;

impl FormatCodec for Vcf {
    fn format_id(&self) -> u8 {
        FORMAT_VCF
    }
    fn name(&self) -> &'static str {
        "VCF"
    }
    fn scan_vblock(&self, buf: &[u8], max_bytes: usize, final_chunk: bool) -> GzResult<VblockSpan> {
        Ok(super::scan_text_vblock(buf, max_bytes, final_chunk))
    }

    fn to_sections(&self, raw: &[u8]) -> GzResult<Vec<SectionData>> {
        let (hdr, rest) = split_header_prefix(raw, |l| l.starts_with(b"#"));
        let mut secs = Vec::new();
        if !hdr.is_empty() {
            secs.push(SectionData { kind: vcf_section::HEADER, data: hdr.to_vec() });
        }
        let lines = split_lines(rest);
        let kinds = [
            vcf_section::CHROM,
            vcf_section::POS,
            vcf_section::ID,
            vcf_section::REF,
            vcf_section::ALT,
            vcf_section::QUAL,
            vcf_section::FILTER,
            vcf_section::INFO,
            vcf_section::FORMAT,
            vcf_section::SAMPLES,
        ];
        let mut cols: Vec<Vec<&[u8]>> = vec![Vec::new(); 10];
        // SAMPLES 列需要把第 9 个之后的字段用 \t 连接，单独存放拥有所有权的字节。
        let mut samples_joined: Vec<Vec<u8>> = Vec::new();
        for line in &lines {
            let f: Vec<&[u8]> = line.split(|&b| b == b'\t').collect();
            #[expect(clippy::needless_range_loop, reason = "同时按 c 索引 cols 与 f")]
            for c in 0..9 {
                cols[c].push(f.get(c).copied().unwrap_or(b""));
            }
            let joined = if f.len() > 9 { join_bytes(&f[9..], b'\t') } else { Vec::new() };
            samples_joined.push(joined);
        }
        for c in 0..9 {
            if c == 1 {
                // POS 列：差值数值编码优先（kind 21）；失败回退文本列（kind 12，旧布局）
                if let Some(data) = pack_pos_delta(&cols[c]) {
                    secs.push(SectionData { kind: vcf_section::POS_DELTA, data });
                    continue;
                }
            }
            secs.push(SectionData { kind: kinds[c], data: pack_columns(&cols[c]) });
        }
        let refs: Vec<&[u8]> = samples_joined.iter().map(|s| s.as_slice()).collect();
        secs.push(SectionData { kind: vcf_section::SAMPLES, data: pack_columns(&refs) });
        Ok(secs)
    }

    fn from_sections(&self, sections: &[SectionData]) -> GzResult<Vec<u8>> {
        let get = |kind: u8| -> &[u8] {
            sections.iter().find(|s| s.kind == kind).map(|s| s.data.as_slice()).unwrap_or(&[])
        };
        let hdr = sections
            .iter()
            .find(|s| s.kind == vcf_section::HEADER)
            .map(|s| s.data.as_slice())
            .unwrap_or(&[]);
        // R4：扁平列解包（偏移表 + 借用数据段），行直接写入 out、零中间缓冲——
        // 旧逐字段 Vec<Vec<u8>> 方案每 worker 每块 ~86 万次小分配，glibc 每线程
        // arena 再放大碎片（实测解压 RSS 655MB@32t vs 64MB@1t，随线程线性涨）。
        let (chrom_off, chrom_data) = unpack_columns_flat(get(vcf_section::CHROM))?;
        let n = chrom_off.len() - 1;
        // POS：差值数值段（kind 21）优先；老文件/非数值 POS 为文本列（kind 12）
        let pos_vals: Option<Vec<u64>> = match sections.iter().find(|s| s.kind == vcf_section::POS_DELTA) {
            Some(p) => Some(unpack_pos_values(&p.data)?),
            None => None,
        };
        let (pos_off, pos_data): (Vec<u32>, &[u8]) = match &pos_vals {
            Some(_) => (Vec::new(), &[]),
            None => unpack_columns_flat(get(vcf_section::POS))?,
        };
        let pos_count = match &pos_vals {
            Some(v) => v.len(),
            None => pos_off.len() - 1,
        };
        if pos_count != n {
            return Err(GzError::InvalidFile(format!(
                "VCF POS 列计数 {} 与 CHROM {} 不一致",
                pos_count, n
            )));
        }
        // 8 个固定列之外的列：ID/REF/ALT/QUAL/FILTER/INFO/FORMAT/SAMPLES
        let cols = [
            unpack_columns_flat(get(vcf_section::ID))?,
            unpack_columns_flat(get(vcf_section::REF))?,
            unpack_columns_flat(get(vcf_section::ALT))?,
            unpack_columns_flat(get(vcf_section::QUAL))?,
            unpack_columns_flat(get(vcf_section::FILTER))?,
            unpack_columns_flat(get(vcf_section::INFO))?,
            unpack_columns_flat(get(vcf_section::FORMAT))?,
            unpack_columns_flat(get(vcf_section::SAMPLES))?,
        ];
        let mut out = Vec::with_capacity(
            hdr.len()
                + chrom_data.len()
                + pos_data.len()
                + pos_vals.as_ref().map_or(0, |v| v.len()) * 20
                + cols.iter().map(|(_, d)| d.len()).sum::<usize>()
                + n * 24
                + 64,
        );
        out.extend_from_slice(hdr);
        let mut tmp = [0u8; 20];
        for i in 0..n {
            let mut wrote = 0usize;
            // join_bytes 语义的零拷贝展开：首个字段前无 \t，其余字段前置 \t
            macro_rules! fld {
                ($s:expr) => {{
                    if wrote > 0 {
                        out.push(b'\t');
                    }
                    out.extend_from_slice($s);
                    wrote += 1;
                }};
            }
            fld!(&chrom_data[chrom_off[i] as usize..chrom_off[i + 1] as usize]);
            match &pos_vals {
                Some(vals) => {
                    let dec = write_u64_dec(&mut tmp, vals[i]);
                    fld!(dec);
                }
                None => fld!(&pos_data[pos_off[i] as usize..pos_off[i + 1] as usize]),
            }
            for c in 0..6 {
                let (off, data) = &cols[c];
                fld!(&data[off[i] as usize..off[i + 1] as usize]);
            }
            let (fo, fd) = &cols[6]; // FORMAT
            let fmt = &fd[fo[i] as usize..fo[i + 1] as usize];
            if !fmt.is_empty() {
                fld!(fmt);
            }
            let (so, sd) = &cols[7]; // SAMPLES
            let smp = &sd[so[i] as usize..so[i + 1] as usize];
            if !smp.is_empty() {
                // 样本列按 \t 再拆分（切片借用，零拷贝）
                for part in smp.split(|&b| b == b'\t') {
                    fld!(part);
                }
            }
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

/// 并行解析 VCF：按行边界切块，rayon 并行解析各块，按序合并（结果与串行一致）。
///
/// 时间 O(总行数)，空间 O(输入)；并行度 = 块数（受 rayon 线程数限制）。
pub fn parse_vcf_parallel(raw: &[u8], block_bytes: usize) -> GzResult<VcfData> {
    use rayon::prelude::*;
    let ranges = super::split_at_newlines(raw, block_bytes);
    let parts: Vec<GzResult<VcfData>> =
        ranges.par_iter().map(|(s, e)| parse_vcf(&raw[*s..*e])).collect();
    let mut header = VcfHeader::default();
    let mut records = Vec::new();
    for (idx, p) in parts.into_iter().enumerate() {
        let d = p?;
        if idx == 0 {
            header = d.header;
        }
        records.extend(d.records);
    }
    Ok(VcfData { header, records })
}

#[cfg(test)]
mod tests {
    use super::*;

    const SAMPLE: &str = "\
##fileformat=VCFv4.2
##INFO=<ID=DP,Number=1,Type=Integer,Description=\"Depth\">
##FORMAT=<ID=GT,Number=1,Type=String,Description=\"Genotype\">
#CHROM	POS	ID	REF	ALT	QUAL	FILTER	INFO	FORMAT	S1	S2
chr1	100	.	A	G	30	PASS	DP=10	GT	0/1	1|0
chr1	200	rs1	C	T,G	.	.	DP=5	GT:DP	./.	0/1:7
";

    #[test]
    fn parse_header_and_records() {
        let v = parse_vcf(SAMPLE.as_bytes()).unwrap();
        assert_eq!(v.header.meta.len(), 3);
        assert_eq!(v.header.samples, vec!["S1", "S2"]);
        assert_eq!(v.records.len(), 2);
        assert_eq!(v.records[0].chrom, "chr1");
        assert_eq!(v.records[1].alt_alleles(), vec!["T", "G"]);
    }

    #[test]
    fn genotype_phased_and_missing() {
        let v = parse_vcf(SAMPLE.as_bytes()).unwrap();
        let g0 = v.records[0].genotype(0).unwrap().unwrap();
        assert_eq!(g0.alleles, vec![Allele::Idx(0), Allele::Idx(1)]);
        assert!(!g0.phased);
        let g1 = v.records[0].genotype(1).unwrap().unwrap();
        assert!(g1.phased);
        assert_eq!(g1.alleles, vec![Allele::Idx(1), Allele::Idx(0)]);
        let g2 = v.records[1].genotype(0).unwrap().unwrap();
        assert_eq!(g2.alleles, vec![Allele::Missing, Allele::Missing]);
    }

    #[test]
    fn multiallelic_gt() {
        let g = parse_gt("0/1/2").unwrap();
        assert_eq!(g.alleles, vec![Allele::Idx(0), Allele::Idx(1), Allele::Idx(2)]);
        assert!(!g.phased);
    }

    #[test]
    fn illegal_gt_errors() {
        assert!(parse_gt("a/b").is_err());
        assert!(parse_gt("").is_err());
    }

    #[test]
    fn roundtrip_bytes() {
        let v = parse_vcf(SAMPLE.as_bytes()).unwrap();
        assert_eq!(vcf_to_bytes(&v), SAMPLE.as_bytes());
    }

    #[test]
    fn pos_delta_roundtrip_and_fallback() {
        let vcf = Vcf;
        let hdr = "##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n";
        // 连续 + 跳变 + 重复坐标 → 差值段（kind 21），round-trip 逐字节一致
        let data = format!(
            "{hdr}20\t1\t.\tN\t<NON_REF>\t.\t.\t.\n\
             20\t2\t.\tN\t<NON_REF>\t.\t.\t.\n\
             20\t5\t.\tA\tT\t.\t.\t.\n\
             20\t5\t.\tC\tG\t.\t.\t.\n\
             20\t999999\t.\tG\tA\t.\t.\t.\n"
        );
        let secs = vcf.to_sections(data.as_bytes()).unwrap();
        assert!(secs.iter().any(|s| s.kind == vcf_section::POS_DELTA), "数值 POS 应走差值段");
        assert!(!secs.iter().any(|s| s.kind == vcf_section::POS), "差值段与文本段互斥");
        assert_eq!(vcf.from_sections(&secs).unwrap(), data.as_bytes(), "round-trip 逐字节");
        // 非数值 POS → 回退文本列（kind 12），仍无损
        let bad = format!("{hdr}20\tx1\t.\tN\t<NON_REF>\t.\t.\t.\n");
        let secs2 = vcf.to_sections(bad.as_bytes()).unwrap();
        assert!(secs2.iter().any(|s| s.kind == vcf_section::POS), "非数值 POS 回退文本列");
        assert_eq!(vcf.from_sections(&secs2).unwrap(), bad.as_bytes());
        // 前导零 → 回退文本（round-trip 校验拦截）
        let lz = format!("{hdr}20\t007\t.\tN\t<NON_REF>\t.\t.\t.\n");
        let secs3 = vcf.to_sections(lz.as_bytes()).unwrap();
        assert!(secs3.iter().any(|s| s.kind == vcf_section::POS), "前导零应回退文本列");
        assert_eq!(vcf.from_sections(&secs3).unwrap(), lz.as_bytes());
    }
}
