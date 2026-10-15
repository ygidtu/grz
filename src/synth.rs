//! 可复现的合成基因组数据生成器（固定 seed，无外部依赖）。
//!
//! 用于基准测试与集成测试的确定性输入。生成器覆盖 VCF / SAM / BAM / FASTQ。
use crate::parse::bam::bam_to_bgzf;
use crate::parse::bam::{BamData, BamHeader, BamRecord};

/// 极简确定性 LCG（xorshift64*），保证跨平台可复现。
pub struct Rng(pub u64);
impl Rng {
    pub fn new(seed: u64) -> Self {
        Rng(if seed == 0 { 0x9E3779B97F4A7C15 } else { seed })
    }
    pub fn next_u64(&mut self) -> u64 {
        let mut x = self.0;
        x ^= x >> 12;
        x ^= x << 25;
        x ^= x >> 27;
        self.0 = x;
        x.wrapping_mul(0x2545F4914F6CDD1D)
    }
    pub fn below(&mut self, n: u64) -> u64 {
        self.next_u64() % n
    }
    pub fn chance(&mut self, num: u64, den: u64) -> bool {
        self.below(den) < num
    }
}

const BASES: &[u8] = b"ACGT";

/// 生成合成 FASTQ（Phred+33）。
pub fn synth_fastq(records: usize, read_len: usize, seed: u64) -> Vec<u8> {
    let mut r = Rng::new(seed);
    let mut out = Vec::with_capacity(records * (read_len * 2 + 16));
    for i in 0..records {
        out.extend_from_slice(format!("@read_{i}\n").as_bytes());
        for _ in 0..read_len {
            out.push(BASES[r.below(4) as usize]);
        }
        out.extend_from_slice(b"\n+\n");
        for _ in 0..read_len {
            out.push(33 + r.below(40) as u8); // Q0..Q39
        }
        out.push(b'\n');
    }
    out
}

/// 生成合成 VCF（含 GT，二倍体，混合 phased/unphased/缺失/多 ALT）。
pub fn synth_vcf(variants: usize, samples: usize, seed: u64) -> Vec<u8> {
    let mut r = Rng::new(seed);
    let mut out = Vec::new();
    out.extend_from_slice(b"##fileformat=VCFv4.2\n");
    out.extend_from_slice(b"##FORMAT=<ID=GT,Number=1,Type=String,Description=\"Genotype\">\n");
    out.extend_from_slice(b"#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT");
    for s in 0..samples {
        out.push(b'\t');
        out.extend_from_slice(format!("SAMPLE{s}").as_bytes());
    }
    out.push(b'\n');
    for i in 0..variants {
        out.extend_from_slice(b"chr1\t");
        out.extend_from_slice((i + 1).to_string().as_bytes());
        out.extend_from_slice(b"\t.\t");
        out.push(BASES[r.below(4) as usize]);
        out.push(b'\t');
        if r.chance(1, 10) {
            out.extend_from_slice(b"A,C,G"); // 多等位基因
        } else {
            out.push(BASES[r.below(4) as usize]);
        }
        out.extend_from_slice(b"\t30\tPASS\tDP=10\tGT");
        #[expect(clippy::same_item_push, reason = "循环体内还追加其它内容，非纯重复 push")]
        for _ in 0..samples {
            out.push(b'\t');
            match r.below(6) {
                0 => out.extend_from_slice(b"0/0"),
                1 => out.extend_from_slice(b"0/1"),
                2 => out.extend_from_slice(b"1/1"),
                3 => out.extend_from_slice(b"./."),
                4 => out.extend_from_slice(b"1|0"),
                _ => out.extend_from_slice(b"0|1"),
            }
        }
        out.push(b'\n');
    }
    out
}

/// 生成合成 SAM。
pub fn synth_sam(records: usize, read_len: usize, seed: u64) -> Vec<u8> {
    let mut r = Rng::new(seed);
    let mut out = Vec::new();
    out.extend_from_slice(b"@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:chr1\tLN:100000000\n");
    for i in 0..records {
        out.extend_from_slice(
            format!("read_{i}\t0\tchr1\t{}\t60\t{read_len}M\t*\t0\t0\t", i + 1).as_bytes(),
        );
        for _ in 0..read_len {
            out.push(BASES[r.below(4) as usize]);
        }
        out.push(b'\t');
        for _ in 0..read_len {
            out.push(33 + r.below(40) as u8);
        }
        out.extend_from_slice(b"\tNM:i:0\n");
    }
    out
}

/// 生成合成 BAM（BGZF 字节）。
pub fn synth_bam(records: usize, read_len: usize, seed: u64) -> Vec<u8> {
    let mut r = Rng::new(seed);
    let mut recs = Vec::with_capacity(records);
    for i in 0..records {
        let mut seq = Vec::with_capacity(read_len);
        let mut qual = Vec::with_capacity(read_len);
        for _ in 0..read_len {
            seq.push(BASES[r.below(4) as usize]);
            qual.push(r.below(40) as u8);
        }
        let qname = format!("read_{i}");
        let mut rn = qname.into_bytes();
        rn.push(0);
        while rn.len() % 4 != 0 {
            rn.push(0); // 对齐填充，使 CIGAR 4 字节对齐
        }
        recs.push(BamRecord {
            read_name: rn,
            flag: 0,
            ref_id: 0,
            pos: i as i32,
            mapq: 60,
            bin: 4681,
            next_ref_id: -1,
            next_pos: -1,
            tlen: 0,
            cigar: vec![((read_len as u32) << 4)],
            seq,
            seq_pad: 0,
            qual,
            tags: b"NMC\0".to_vec(),
        });
    }
    let d = BamData {
        header: BamHeader {
            text: "@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:chr1\tLN:100000000\n".to_string(),
            refs: vec![("chr1".to_string(), 100_000_000)],
        },
        records: recs,
    };
    bam_to_bgzf(&d).unwrap()
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::parse::{bam::parse_bam, sam::parse_sam, vcf::parse_vcf};

    #[test]
    fn synth_vcf_parses() {
        let raw = synth_vcf(100, 5, 1);
        let v = parse_vcf(&raw).unwrap();
        assert_eq!(v.records.len(), 100);
        assert_eq!(v.header.samples.len(), 5);
    }

    #[test]
    fn synth_sam_parses() {
        let raw = synth_sam(100, 40, 2);
        let s = parse_sam(&raw).unwrap();
        assert_eq!(s.records.len(), 100);
    }

    #[test]
    fn synth_bam_parses() {
        let raw = synth_bam(100, 40, 3);
        let b = parse_bam(&raw).unwrap();
        assert_eq!(b.records.len(), 100);
    }

    #[test]
    fn deterministic() {
        assert_eq!(synth_fastq(50, 30, 42), synth_fastq(50, 30, 42));
    }
}
