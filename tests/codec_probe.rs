//! 诊断：Codec 层对"模板 QNAME 段二进制"的可逆性
use genozip_rs::compress::Strategy;
use genozip_rs::container::{self, CompressOptions};
use genozip_rs::parse::fastq::Fastq;

#[test]
fn probe_template_codec_roundtrip() {
    // 构造位宽一致的名字 → 模板编码生效
    let mut raw = Vec::new();
    for i in 0..50 {
        raw.extend_from_slice(format!("@read{i:04}\nACGT\n+\nIIII\n").as_bytes());
    }
    let recs = Fastq::parse_records(&raw).unwrap();
    let secs = Fastq::sections_from(&recs);
    let qname = &secs[1].data;
    assert_eq!(qname[0], 0x01, "模板编码应生效");
    println!("QNAME 模板段 {} 字节: {:02x?}", qname.len(), &qname[..40.min(qname.len())]);
    // 对模板段逐个 codec 做编码→解码，验证可逆
    for codec_id in 0..4u8 {
        let codec = genozip_rs::coder::Codec::from_id(codec_id).unwrap();
        let enc = codec.encode(qname).unwrap();
        let back = codec.decode(&enc, qname.len()).unwrap();
        println!(
            "codec={} enc_len={} roundtrip={}",
            codec_id,
            enc.len(),
            back == *qname
        );
    }
}

#[test]
fn probe_container_paired_roundtrip() {
    let mut r1 = Vec::new();
    let mut r2 = Vec::new();
    for i in 0..200 {
        r1.extend_from_slice(format!("@read{i:04}/1\nACGTACGTACGT\n+\nIIIIIIIIIIII\n").as_bytes());
        r2.extend_from_slice(format!("@read{i:04}/2\nTTTTGGGGCCCC\n+\nJJJJJJJJJJJJ\n").as_bytes());
    }
    let opts = CompressOptions {
        vblock_bytes: 1 << 20,
        strategy: Strategy::Auto,
        level: 6,
        threads: 0,
        checksum: true,
        reference: None,
        embed_reference: false,
        fast: false,
        max_ratio: false,
    };
    let mut buf = Vec::new();
    container::compress_paired(&r1, &r2, &mut buf, &Fastq, &opts, "a_1.fastq", "a_2.fastq").unwrap();
    // R2 子容器含引用 R1 的联合段 → 必须整体同步解压
    let mut out1 = Vec::new();
    let mut out2 = Vec::new();
    let mut cur = std::io::Cursor::new(&buf[..]);
    let (_meta, len1, len2) = container::read_paired_header(&mut cur).unwrap();
    let meta_end = cur.position() as usize;
    let (s1, s2) = container::decompress_paired_sync(
        &buf[meta_end..meta_end + len1],
        &buf[meta_end + len1..meta_end + len1 + len2],
        &mut out1,
        &mut out2,
        false,
        6,
    )
    .unwrap();
    assert_eq!(out1, r1, "g1 roundtrip");
    assert_eq!(out2, r2, "g2 roundtrip");
    assert_eq!(s1.record_count, 200);
    assert_eq!(s2.record_count, 200);
}
