//! 集成测试：并行=串行一致性、VCF→PBWT 端到端、四格式容器往返、损坏检测。
use genozip_rs::compress::{Compressor, Strategy};
use genozip_rs::container::{self, CompressOptions};
use genozip_rs::parse::bam::{self, Bam};
use genozip_rs::parse::sam::{self, Sam, SamWithRef};
use genozip_rs::parse::vcf::{self, Vcf};
use genozip_rs::parse::FormatCodec;
use genozip_rs::pbwt::{self, MissingPolicy};
use genozip_rs::synth;

fn opts(vblock: usize) -> CompressOptions {
    CompressOptions {
        vblock_bytes: vblock,
        strategy: Strategy::Auto,
        level: 6,
        threads: 0,
        checksum: true,
        reference: None,
        embed_reference: false,
        fast: false,
        best: false,
    }
}

// ---------------- 并行 = 串行 ----------------

#[test]
fn vcf_parallel_equals_serial() {
    let raw = synth::synth_vcf(5_000, 20, 11);
    let s = vcf::parse_vcf(&raw).unwrap();
    let p = vcf::parse_vcf_parallel(&raw, 1 << 16).unwrap();
    assert_eq!(s.header.samples, p.header.samples);
    assert_eq!(s.records.len(), p.records.len());
    for i in 0..s.records.len() {
        assert_eq!(s.records[i].pos, p.records[i].pos);
        assert_eq!(s.records[i].samples, p.records[i].samples);
    }
}

#[test]
fn sam_parallel_equals_serial() {
    let raw = synth::synth_sam(5_000, 60, 12);
    let s = sam::parse_sam(&raw).unwrap();
    let p = sam::parse_sam_parallel(&raw, 1 << 16).unwrap();
    assert_eq!(s.records.len(), p.records.len());
    for i in 0..s.records.len() {
        assert_eq!(s.records[i].qname, p.records[i].qname);
        assert_eq!(s.records[i].seq, p.records[i].seq);
    }
}

#[test]
fn bam_parallel_equals_serial() {
    let bgzf = synth::synth_bam(5_000, 60, 13);
    let s = bam::parse_bam(&bgzf).unwrap();
    let p = bam::parse_bam_parallel(&bgzf, 1 << 16).unwrap();
    assert_eq!(s.records.len(), p.records.len());
    for i in 0..s.records.len() {
        assert_eq!(s.records[i].qname(), p.records[i].qname());
        assert_eq!(s.records[i].pos, p.records[i].pos);
        assert_eq!(s.records[i].seq, p.records[i].seq);
    }
}

// ---------------- VCF → PBWT 端到端 ----------------

#[test]
fn vcf_to_pbwt_end_to_end() {
    let raw = synth::synth_vcf(2_000, 50, 21);
    let v = vcf::parse_vcf(&raw).unwrap();
    let mat = pbwt::build_genotype_matrix(&v, MissingPolicy::Fill(0)).unwrap();
    assert_eq!(mat.m, 2_000);
    assert_eq!(mat.k, 100);
    let enc = pbwt::encode_pbwt(&mat);
    let back = pbwt::decode_pbwt(&enc);
    assert_eq!(back.alleles, mat.alleles);
    // 并行编码与串行一致
    let encp = pbwt::encode_pbwt_parallel(&mat);
    assert_eq!(enc.sorted_columns, encp.sorted_columns);
    assert_eq!(enc.final_order, encp.final_order);
}

#[test]
fn pbwt_build_parallel_equals_serial() {
    let raw = synth::synth_vcf(2_000, 40, 22);
    let v = vcf::parse_vcf(&raw).unwrap();
    let s = pbwt::build_genotype_matrix(&v, MissingPolicy::Fill(0)).unwrap();
    let p = pbwt::build_genotype_matrix_parallel(&v, MissingPolicy::Fill(0)).unwrap();
    assert_eq!(s.alleles, p.alleles);
}

#[test]
fn pbwt_missing_policy_fill_vs_sentinel() {
    let raw = b"##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tA\tB\nchr1\t1\t.\tA\tG\t.\t.\t.\tGT\t./.\t0/1\n";
    let v = vcf::parse_vcf(raw).unwrap();
    let fill = pbwt::build_genotype_matrix(&v, MissingPolicy::Fill(0)).unwrap();
    assert_eq!(fill.alleles[0], vec![0, 0, 0, 1]); // ./. -> 0,0 ; 0/1 -> 0,1
    let sent = pbwt::build_genotype_matrix(&v, MissingPolicy::Sentinel).unwrap();
    assert_eq!(sent.alleles[0][0], pbwt::SENTINEL);
}

// ---------------- 容器往返 ----------------

#[test]
fn vcf_container_roundtrip_bytes() {
    let raw = synth::synth_vcf(3_000, 30, 31);
    let c = container::compress(&raw, &Vcf, &opts(1 << 20)).unwrap();
    assert_eq!(container::decompress(&c).unwrap(), raw);
    assert!(container::verify(&c).is_ok());
}

#[test]
fn sam_container_roundtrip_bytes() {
    let raw = synth::synth_sam(3_000, 80, 32);
    let c = container::compress(&raw, &Sam, &opts(1 << 20)).unwrap();
    assert_eq!(container::decompress(&c).unwrap(), raw);
}

#[test]
fn fastq_container_roundtrip_bytes() {
    let raw = synth::synth_fastq(3_000, 80, 33);
    let c = container::compress(&raw, &genozip_rs::parse::fastq::Fastq, &opts(1 << 20)).unwrap();
    assert_eq!(container::decompress(&c).unwrap(), raw);
}

#[test]
fn bam_container_roundtrip_raw_bytes() {
    // 容器对“原始 BAM 字节”做字节级往返；CLI 再负责 BGZF 封装。
    let bgzf = synth::synth_bam(3_000, 80, 34);
    let raw = bam::bgzf_decompress(&bgzf).unwrap();
    let c = container::compress(&raw, &Bam, &opts(1 << 20)).unwrap();
    let back = container::decompress(&c).unwrap();
    assert_eq!(back, raw);
    // 语义：重新解析记录一致
    let a = bam::parse_bam_raw(&raw).unwrap();
    let b = bam::parse_bam_raw(&back).unwrap();
    assert_eq!(a.records.len(), b.records.len());
    assert_eq!(a.records[10].qname(), b.records[10].qname());
}

#[test]
fn bam_parallel_bgzf_members_are_valid_bgzf() {
    // R3：BgzfMember 模式（解压关键路径）——输出 = 各 VBlock 成员流拼接 + 流尾单 EOF；
    // 须为合法 BGZF（bgzf_decompress 全量可读），且还原后与原 BAM 字节逐字节一致。
    // 小 vblock → 多块，验证跨块成员拼接。
    let bgzf = synth::synth_bam(3_000, 80, 34);
    let raw = bam::bgzf_decompress(&bgzf).unwrap();
    let c = container::compress(&raw, &Bam, &opts(4096)).unwrap();
    let mut out = Vec::new();
    container::decompress_parallel(&c[..], &mut out, None, 4, 6, container::OutFlavor::BgzfMember)
        .unwrap();
    assert!(out.ends_with(bam::BGZF_EOF), "尾部须为 BGZF EOF 成员");
    assert_eq!(bam::bgzf_decompress(&out).unwrap(), raw);
}

#[test]
fn multi_vblock_roundtrip_all_formats() {
    for (fmt, raw) in [
        (&Vcf as &dyn FormatCodec, synth::synth_vcf(2_000, 10, 41)),
        (&Sam as &dyn FormatCodec, synth::synth_sam(2_000, 60, 42)),
        (&genozip_rs::parse::fastq::Fastq as &dyn FormatCodec, synth::synth_fastq(2_000, 60, 43)),
    ] {
        let c = container::compress(&raw, fmt, &opts(4096)).unwrap(); // 小 vblock → 多块
        assert_eq!(container::decompress(&c).unwrap(), raw, "format {}", fmt.name());
    }
}

// ---------------- 损坏检测 ----------------

#[test]
fn corrupt_container_detected() {
    let raw = synth::synth_vcf(500, 10, 51);
    let mut c = container::compress(
        &raw,
        &Vcf,
        &CompressOptions {
            vblock_bytes: 1 << 20,
            strategy: Strategy::Fixed(Compressor::Stored),
            level: 0,
            threads: 0,
            checksum: true,
            reference: None,
            embed_reference: false,
            fast: false,
            best: false,
        },
    )
    .unwrap();
    let mid = c.len() / 2;
    c[mid] ^= 0xFF;
    assert!(container::decompress(&c).is_err());
}

#[test]
fn bgzf_corrupt_detected() {
    let mut z = synth::synth_bam(200, 50, 52);
    let mid = z.len() / 2;
    z[mid] ^= 0xFF;
    assert!(bam::bgzf_decompress(&z).is_err());
}

// ---------------- 参考差分（ART）与 gpos ----------------

use genozip_rs::parse::bam::{BamData, BamHeader, BamRecord, BamWithRef};
use genozip_rs::reference::Reference;
use std::sync::Arc;

/// 构造一个“读段完全来自参考”的 BAM（ART 应几乎零错配）+ 对应 FASTA。
/// 参考用伪随机碱基，使普通 SEQ 列难以压缩，从而凸显 ART 差分收益。
fn make_ref_match_bam(n: usize, read_len: usize) -> (Vec<u8>, Vec<u8>) {
    let mut rng = synth::Rng::new(0xC0FFEE);
    let refseq: Vec<u8> =
        (0..(n * read_len + 1000)).map(|_| b"ACGT"[rng.below(4) as usize]).collect();
    let mut fasta = String::from(">chr1\n");
    for chunk in refseq.chunks(60) {
        fasta.push_str(std::str::from_utf8(chunk).unwrap());
        fasta.push('\n');
    }
    let mut recs = Vec::new();
    for i in 0..n {
        let pos = i * read_len;
        let mut rn = format!("read_{i}").into_bytes();
        rn.push(0);
        while rn.len() % 4 != 0 {
            rn.push(0);
        }
        recs.push(BamRecord {
            read_name: rn,
            flag: 0,
            ref_id: 0,
            pos: pos as i32,
            mapq: 60,
            bin: 4681,
            next_ref_id: -1,
            next_pos: -1,
            tlen: 0,
            cigar: vec![((read_len as u32) << 4)],
            seq: refseq[pos..pos + read_len].to_vec(), // 与参考完全一致
            seq_pad: 0,
            qual: vec![30; read_len],
            tags: Vec::new(),
        });
    }
    let d = BamData {
        header: BamHeader {
            text: "@HD\tVN:1.6\n@SQ\tSN:chr1\tLN:100000\n".to_string(),
            refs: vec![("chr1".to_string(), 100000)],
        },
        records: recs,
    };
    (fasta.into_bytes(), bam::bam_to_bgzf(&d).unwrap())
}

fn seq_section_comp(container: &[u8]) -> u32 {
    let p = container::parse_container(container).unwrap();
    p.vblocks
        .iter()
        .flat_map(|v| v.sections.iter())
        .filter(|s| s.meta.kind == 61 || s.meta.kind == 65) // SEQ: 61=ART blob/旧 ASCII, 65=no-ref 4bit 打包
        .map(|s| s.meta.comp_len)
        .sum()
}

#[test]
fn art_roundtrip_is_byte_exact_and_shrinks_seq() {
    let (fasta, bgzf) = make_ref_match_bam(2000, 100);
    let raw = bam::bgzf_decompress(&bgzf).unwrap();
    let reference = Arc::new(Reference::from_fasta(&fasta).unwrap());

    // 无参考：SEQ 段较大
    let c_plain = container::compress(&raw, &Bam, &opts(1 << 20)).unwrap();
    // 有参考（ART）：SEQ 段应显著变小
    let opts_ref = CompressOptions {
        vblock_bytes: 1 << 20,
        strategy: Strategy::Auto,
        level: 6,
        threads: 0,
        checksum: true,
        reference: Some(reference.clone()),
        embed_reference: false,
        fast: false,
        best: false,
    };
    let c_art = container::compress(&raw, &BamWithRef::new(reference.clone()), &opts_ref).unwrap();
    assert!(
        seq_section_comp(&c_art) * 4 < seq_section_comp(&c_plain),
        "ART 应大幅缩小 SEQ: art={} plain={}",
        seq_section_comp(&c_art),
        seq_section_comp(&c_plain)
    );

    // ART 解压需参考，且原始 BAM 字节级一致
    let mut out = Vec::new();
    container::decompress_stream(&c_art[..], &mut out, Some(reference)).unwrap();
    assert_eq!(out, raw, "ART 往返必须字节级还原原始 BAM");
}

#[test]
fn art_decompress_requires_reference() {
    let (fasta, bgzf) = make_ref_match_bam(100, 60);
    let raw = bam::bgzf_decompress(&bgzf).unwrap();
    let reference = Arc::new(Reference::from_fasta(&fasta).unwrap());
    let opts_ref = CompressOptions {
        vblock_bytes: 1 << 20,
        strategy: Strategy::Auto,
        level: 6,
        threads: 0,
        checksum: true,
        reference: Some(reference.clone()),
        embed_reference: false,
        fast: false,
        best: false,
    };
    let c = container::compress(&raw, &BamWithRef::new(reference), &opts_ref).unwrap();
    // 不提供参考应报错
    assert!(container::decompress(&c).is_err());
}

#[test]
fn art_wrong_reference_detected() {
    let (fasta, bgzf) = make_ref_match_bam(100, 60);
    let raw = bam::bgzf_decompress(&bgzf).unwrap();
    let reference = Arc::new(Reference::from_fasta(&fasta).unwrap());
    let opts_ref = CompressOptions {
        vblock_bytes: 1 << 20,
        strategy: Strategy::Auto,
        level: 6,
        threads: 0,
        checksum: true,
        reference: Some(reference.clone()),
        embed_reference: false,
        fast: false,
        best: false,
    };
    let c = container::compress(&raw, &BamWithRef::new(reference), &opts_ref).unwrap();
    // 用不同参考解压 → 摘要不符
    let wrong = Arc::new(Reference::from_fasta(b">chr1\nAAAA\n").unwrap());
    let mut out = Vec::new();
    assert!(container::decompress_stream(&c[..], &mut out, Some(wrong)).is_err());
}

#[test]
fn gpos_delta_shrinks_pos_section() {
    // 排序坐标：delta 后 POS 段应远小于定宽 i32
    let (_fasta, bgzf) = make_ref_match_bam(5000, 100);
    let raw = bam::bgzf_decompress(&bgzf).unwrap();
    let c = container::compress(&raw, &Bam, &opts(1 << 20)).unwrap();
    let p = container::parse_container(&c).unwrap();
    let pos_comp: u32 = p
        .vblocks
        .iter()
        .flat_map(|v| v.sections.iter())
        .filter(|s| s.meta.kind == 54)
        .map(|s| s.meta.comp_len)
        .sum();
    // 5000 条 * 4 字节 = 20000 定宽；delta+压缩应远小于此
    assert!(pos_comp < 5000, "gpos 差分应显著压缩 POS: {pos_comp}");
}

// ---------------- SAM ART（参考差分扩展到 SAM） ----------------

/// 构造“读段完全来自参考”的 SAM + 对应 FASTA（参考用伪随机碱基，凸显差分收益）。
fn make_ref_match_sam(n: usize, read_len: usize) -> (Vec<u8>, Vec<u8>) {
    let mut rng = synth::Rng::new(0xBEEF);
    let refseq: Vec<u8> =
        (0..(n * read_len + 1000)).map(|_| b"ACGT"[rng.below(4) as usize]).collect();
    let mut fasta = String::from(">chr1\n");
    for chunk in refseq.chunks(60) {
        fasta.push_str(std::str::from_utf8(chunk).unwrap());
        fasta.push('\n');
    }
    let mut sam = String::from("@HD\tVN:1.6\n@SQ\tSN:chr1\tLN:100000000\n");
    for i in 0..n {
        let pos = i * read_len + 1; // SAM 1-based
        let seq = std::str::from_utf8(&refseq[i * read_len..i * read_len + read_len]).unwrap();
        let qual: String = (0..read_len).map(|_| 'I').collect();
        sam.push_str(&format!(
            "read_{i}\t0\tchr1\t{pos}\t60\t{read_len}M\t*\t0\t0\t{seq}\t{qual}\tNM:i:0\n"
        ));
    }
    (fasta.into_bytes(), sam.into_bytes())
}

fn sam_seq_comp(c: &[u8]) -> u32 {
    let p = container::parse_container(c).unwrap();
    p.vblocks
        .iter()
        .flat_map(|v| v.sections.iter())
        .filter(|s| s.meta.kind == 40) // SEQ
        .map(|s| s.meta.comp_len)
        .sum()
}

#[test]
fn sam_art_roundtrip_byte_exact_and_shrinks_seq() {
    let (fasta, sam) = make_ref_match_sam(2000, 100);
    let reference = Arc::new(Reference::from_fasta(&fasta).unwrap());
    let c_plain = container::compress(&sam, &Sam, &opts(1 << 20)).unwrap();
    let opts_ref = CompressOptions {
        vblock_bytes: 1 << 20,
        strategy: Strategy::Auto,
        level: 6,
        threads: 0,
        checksum: true,
        reference: Some(reference.clone()),
        embed_reference: false,
        fast: false,
        best: false,
    };
    let c_art = container::compress(&sam, &SamWithRef::new(reference.clone()), &opts_ref).unwrap();
    assert!(
        sam_seq_comp(&c_art) * 4 < sam_seq_comp(&c_plain),
        "SAM ART 应大幅缩小 SEQ: art={} plain={}",
        sam_seq_comp(&c_art),
        sam_seq_comp(&c_plain)
    );
    // 解压需参考，且原始 SAM 文本字节级一致
    let mut out = Vec::new();
    container::decompress_stream(&c_art[..], &mut out, Some(reference)).unwrap();
    assert_eq!(out, sam, "SAM ART 往返必须字节级还原原始 SAM");
}

#[test]
fn sam_art_decompress_requires_reference() {
    let (fasta, sam) = make_ref_match_sam(100, 60);
    let reference = Arc::new(Reference::from_fasta(&fasta).unwrap());
    let opts_ref = CompressOptions {
        vblock_bytes: 1 << 20,
        strategy: Strategy::Auto,
        level: 6,
        threads: 0,
        checksum: true,
        reference: Some(reference.clone()),
        embed_reference: false,
        fast: false,
        best: false,
    };
    let c = container::compress(&sam, &SamWithRef::new(reference), &opts_ref).unwrap();
    assert!(container::decompress(&c).is_err()); // 无参考应报错
}

#[test]
fn art_embed_reference_roundtrip_without_external() {
    // 内嵌参考：解压时不提供外部 --reference，应从容器自动恢复参考。
    let (fasta, bgzf) = make_ref_match_bam(2000, 100);
    let raw = bam::bgzf_decompress(&bgzf).unwrap();
    let reference = Arc::new(Reference::from_fasta(&fasta).unwrap());
    let opts_embed = CompressOptions {
        vblock_bytes: 1 << 20,
        strategy: Strategy::Auto,
        level: 6,
        threads: 0,
        checksum: true,
        reference: Some(reference.clone()),
        embed_reference: true,
        fast: false,
        best: false,
    };
    let c = container::compress(&raw, &BamWithRef::new(reference), &opts_embed).unwrap();
    // decompress 传 None（无外部参考）应从内嵌 blob 自动构造并字节级还原
    let back = container::decompress(&c).unwrap();
    assert_eq!(back, raw, "内嵌参考解压应字节级还原原始 BAM");
    // 内嵌参考经 zstd 压缩，容器仍应远小于原始 BAM
    assert!(c.len() < raw.len(), "内嵌参考后容器应小于原始: {} vs {}", c.len(), raw.len());
}
