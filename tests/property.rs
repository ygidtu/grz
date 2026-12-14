//! 属性测试：任意规范 FASTQ 记录集合都应无损往返。
use genozip_rs::compress::Strategy;
use genozip_rs::container::{self, CompressOptions};
use genozip_rs::parse::fastq::Fastq;
use proptest::prelude::*;
use proptest::strategy::Strategy as _; // 引入 prop_flat_map / prop_filter 等方法

#[derive(Debug, Clone)]
struct Rec {
    name: Vec<u8>,
    seq: Vec<u8>,
    qual: Vec<u8>,
}

fn rec_strategy() -> BoxedStrategy<Rec> {
    (1usize..64) // 真实 FASTQ 的 seq/qual 非空；避免退化空记录
        .prop_flat_map(|len| {
            (
                // name：任意字节，但不能含换行（换行是记录分隔符）
                prop::collection::vec(
                    any::<u8>().prop_filter("name 不能含换行", |b| *b != b'\n'),
                    0..32,
                ),
                prop::collection::vec(
                    prop::sample::select(vec![b'A', b'C', b'G', b'T', b'N']),
                    len,
                ),
                prop::collection::vec(33u8..=126u8, len),
            )
        })
        .prop_map(|(name, seq, qual)| Rec { name, seq, qual })
        .boxed()
}

fn build_raw(records: &[Rec], trailing_nl: bool) -> Vec<u8> {
    let mut raw = Vec::new();
    for (i, r) in records.iter().enumerate() {
        raw.push(b'@');
        raw.extend_from_slice(&r.name);
        raw.push(b'\n');
        raw.extend_from_slice(&r.seq);
        raw.extend_from_slice(b"\n+\n");
        raw.extend_from_slice(&r.qual);
        if trailing_nl || i + 1 < records.len() {
            raw.push(b'\n');
        }
    }
    raw
}

proptest! {
    #[test]
    fn fastq_lossless_roundtrip(records in prop::collection::vec(rec_strategy(), 0..50),
                                vblock_kb in prop::sample::select(vec![0usize, 1, 8, 1024, 1_000_000]),
                                trailing_nl in any::<bool>()) {
        let raw = build_raw(&records, trailing_nl);
        // vblock_kb==0 表示“单块”（用一个足够大的有限值，避免 usize::MAX 触发预分配溢出）。
        let vblock_bytes = if vblock_kb == 0 { 1usize << 40 } else { vblock_kb * 1024 };
        let opts = CompressOptions { vblock_bytes, strategy: Strategy::Auto, level: 6, threads: 0, checksum: true, reference: None, embed_reference: false, fast: false, max_ratio: false };
        let c = container::compress(&raw, &Fastq, &opts).unwrap();
        let back = container::decompress(&c).unwrap();
        prop_assert_eq!(back, raw);
    }
}
