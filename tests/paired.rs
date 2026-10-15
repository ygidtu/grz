//! paired-end FASTQ 单容器：往返、多 VBlock、向后兼容、损坏检测。
use genozip_rs::compress::Strategy;
use genozip_rs::container::{self, CompressOptions};
use genozip_rs::parse::fastq::Fastq;
use genozip_rs::synth;

fn opts(vb: usize) -> CompressOptions {
    CompressOptions {
        vblock_bytes: vb,
        strategy: Strategy::Auto,
        level: 6,
        threads: 0,
        checksum: true,
        reference: None,
        embed_reference: false,
    }
}

#[test]
fn paired_roundtrip_lossless() {
    let r1 = synth::synth_fastq(3000, 80, 101);
    let r2 = synth::synth_fastq(3000, 80, 102);
    let mut c = Vec::new();
    let ps = container::compress_paired(
        &r1,
        &r2,
        &mut c,
        &Fastq,
        &opts(1 << 20),
        "a_1.fastq",
        "a_2.fastq",
    )
    .unwrap();
    assert!(c.starts_with(container::PAIRED_MAGIC));
    assert_eq!(ps.r1.record_count, 3000);
    assert_eq!(ps.r2.record_count, 3000);
    let (meta, g1, g2) = container::decompress_paired(&c[..]).unwrap();
    assert_eq!(meta.name1, "a_1.fastq");
    assert_eq!(meta.name2, "a_2.fastq");
    assert_eq!(container::decompress(&g1).unwrap(), r1);
    assert_eq!(container::decompress(&g2).unwrap(), r2);
}

#[test]
fn paired_multi_vblock() {
    let r1 = synth::synth_fastq(5000, 60, 103);
    let r2 = synth::synth_fastq(5000, 60, 104);
    let mut c = Vec::new();
    container::compress_paired(&r1, &r2, &mut c, &Fastq, &opts(4096), "x_R1.fastq", "x_R2.fastq")
        .unwrap();
    let (_, g1, g2) = container::decompress_paired(&c[..]).unwrap();
    assert_eq!(container::decompress(&g1).unwrap(), r1);
    assert_eq!(container::decompress(&g2).unwrap(), r2);
}

#[test]
fn single_stream_not_mistaken_for_paired() {
    let raw = synth::synth_fastq(1000, 60, 105);
    let c = container::compress(&raw, &Fastq, &opts(1 << 20)).unwrap();
    assert!(!c.starts_with(container::PAIRED_MAGIC));
    // 单流容器走 paired 解析应报错；走单流解压仍正常（向后兼容）。
    assert!(container::decompress_paired(&c[..]).is_err());
    assert_eq!(container::decompress(&c).unwrap(), raw);
}

#[test]
fn paired_corrupt_meta_detected() {
    let r1 = synth::synth_fastq(500, 60, 106);
    let r2 = synth::synth_fastq(500, 60, 107);
    let mut c = Vec::new();
    container::compress_paired(&r1, &r2, &mut c, &Fastq, &opts(1 << 20), "a_1", "a_2").unwrap();
    c[10] ^= 0xFF; // 破坏元数据区（magic 之后）
    assert!(container::decompress_paired(&c[..]).is_err());
}

#[test]
fn paired_stream_roundtrip() {
    // 流式压缩（W 用 Cursor<Vec<u8>>，实现 Write+Seek）→ 全量解析 → 子容器解压一致。
    let r1 = synth::synth_fastq(3000, 80, 111);
    let r2 = synth::synth_fastq(3000, 80, 112);
    let mut buf = std::io::Cursor::new(Vec::new());
    let ps = container::compress_paired_stream(
        &r1[..],
        &r2[..],
        &mut buf,
        &Fastq,
        &opts(1 << 20),
        "a_1.fastq",
        "a_2.fastq",
    )
    .unwrap();
    assert_eq!(ps.r1.record_count, 3000);
    assert_eq!(ps.r2.record_count, 3000);
    let bytes = buf.into_inner();
    assert!(bytes.starts_with(container::PAIRED_MAGIC));
    let (meta, g1, g2) = container::decompress_paired(&bytes[..]).unwrap();
    assert_eq!(meta.name1, "a_1.fastq");
    assert_eq!(meta.name2, "a_2.fastq");
    assert_eq!(container::decompress(&g1).unwrap(), r1);
    assert_eq!(container::decompress(&g2).unwrap(), r2);
}
