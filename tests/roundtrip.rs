//! 集成测试：往返、多 VBlock、损坏检测、元数据。
use genozip_rs::compress::{Compressor, Strategy};
use genozip_rs::container::{self, CompressOptions};
use genozip_rs::parse::fastq::Fastq;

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
@read4
GGGGGGGGGGCCCCCCCCCC
+
ZZZZZZZZZZYYYYYYYYYY
";

fn opts(vblock_bytes: usize, strategy: Strategy) -> CompressOptions {
    CompressOptions {
        vblock_bytes,
        strategy,
        level: 6,
        threads: 0,
        checksum: true,
        reference: None,
        embed_reference: false,
        fast: false,
        max_ratio: false,
    }
}

#[test]
fn roundtrip_single_vblock_auto() {
    let c = container::compress(SAMPLE, &Fastq, &opts(1 << 30, Strategy::Auto)).unwrap();
    let back = container::decompress(&c).unwrap();
    assert_eq!(back, SAMPLE);
}

#[test]
fn roundtrip_each_compressor() {
    for comp in [
        Compressor::Stored,
        Compressor::Flate,
        Compressor::Brotli,
        Compressor::Lz4,
        Compressor::Zstd,
    ] {
        let c = container::compress(SAMPLE, &Fastq, &opts(1 << 30, Strategy::Fixed(comp))).unwrap();
        let back = container::decompress(&c).unwrap();
        assert_eq!(back, SAMPLE, "compressor {comp:?}");
    }
}

#[test]
fn roundtrip_many_vblocks() {
    // 极小的 vblock_bytes，强制切成多个 VBlock，验证分块与索引正确。
    let c = container::compress(SAMPLE, &Fastq, &opts(16, Strategy::Auto)).unwrap();
    let parsed = container::parse_container(&c).unwrap();
    assert!(parsed.vblocks.len() >= 2, "应切成多个 VBlock, 实际 {}", parsed.vblocks.len());
    let back = container::decompress(&c).unwrap();
    assert_eq!(back, SAMPLE);
}

#[test]
fn compression_actually_shrinks_repetitive_fastq() {
    let mut raw = Vec::new();
    for i in 0..2000 {
        raw.extend_from_slice(
            format!(
                "@read{i}\nACGTACGTACGTACGTACGTACGTACGTACGT\n+\nIIIIIIIIIIIIIIIIIIIIIIIIIIIIIIII\n"
            )
            .as_bytes(),
        );
    }
    let c = container::compress(&raw, &Fastq, &opts(1 << 30, Strategy::Auto)).unwrap();
    assert!(c.len() * 4 < raw.len(), "重复 FASTQ 应显著压缩: {} -> {}", raw.len(), c.len());
    assert_eq!(container::decompress(&c).unwrap(), raw);
}

#[test]
fn verify_ok() {
    let c = container::compress(SAMPLE, &Fastq, &opts(1 << 30, Strategy::Auto)).unwrap();
    let r = container::verify(&c).unwrap();
    assert_eq!(r.original_size, SAMPLE.len() as u64);
    assert_eq!(r.record_count, 4);
}

#[test]
fn corrupted_payload_is_detected() {
    let mut c =
        container::compress(SAMPLE, &Fastq, &opts(1 << 30, Strategy::Fixed(Compressor::Stored)))
            .unwrap();
    // 找到第一个 VBlock 的 payload 区域，翻转一个字节。Stored 下 payload 即 coder 输出。
    // 简单起见：翻转靠后的字节（落在某段 payload 内）。
    let mid = c.len() / 2;
    c[mid] ^= 0xFF;
    let res = container::decompress(&c);
    assert!(res.is_err(), "损坏数据必须被检测出");
}

#[test]
fn truncated_file_is_detected() {
    let c = container::compress(SAMPLE, &Fastq, &opts(1 << 30, Strategy::Auto)).unwrap();
    let truncated = &c[..c.len() - 5];
    assert!(container::decompress(truncated).is_err());
}

#[test]
fn info_reports_fields() {
    let c = container::compress(SAMPLE, &Fastq, &opts(1 << 30, Strategy::Auto)).unwrap();
    let m = container::info(&c).unwrap();
    assert_eq!(m.format, "FASTQ");
    assert_eq!(m.record_count, 4);
    assert_eq!(m.original_size, SAMPLE.len() as u64);
    assert_eq!(m.section_breakdown.len(), 5); // QNAME_LEN,QNAME,SEQ_LEN,SEQ,QUAL
}

#[test]
fn raw_passthrough_roundtrip_multi_vblock() {
    use genozip_rs::parse::raw::Raw;
    // 模拟 gz 字节流：gzip 魔数头 + 伪随机体（含全 256 种字节值）
    let mut data: Vec<u8> = vec![0x1f, 0x8b, 0x08, 0x00];
    for i in 0..300_000u32 {
        data.push(i.wrapping_mul(2654435761).rotate_left(13) as u8);
    }
    // 小 VBlock 强制多块（每块独立压缩再拼接，验证字节级还原）
    let c = container::compress(&data, &Raw, &opts(64 * 1024, Strategy::Auto)).unwrap();
    let back = container::decompress(&c).unwrap();
    assert_eq!(back, data, "RAW 直通多 VBlock 往返应字节级一致");
    // 单块路径
    let c1 = container::compress(&data, &Raw, &opts(1 << 30, Strategy::Auto)).unwrap();
    assert_eq!(container::decompress(&c1).unwrap(), data);
}
