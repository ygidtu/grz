//! v2 记录级去重模型测量：rep.bam SEQ 按 ~4MB 分块（管线粒度），
//! 字典+索引表示 × lzma/bsc 压缩，对照现状 4bit+LZMA = 2,876,244 B。
//! 用法：cargo run --release --example seq_dedup_measure -- <file.bam>

use genozip_rs::compress::Compressor;
use genozip_rs::dnamodel::{build_dedup, deserialize_dedup, rebuild_dedup, serialize_dedup};
use genozip_rs::parse::bam::parse_bam;

const LZMA_BASELINE: f64 = 2_876_244.0;

fn main() -> Result<(), Box<dyn std::error::Error>> {
    let path = std::env::args()
        .nth(1)
        .unwrap_or_else(|| concat!(env!("CARGO_MANIFEST_DIR"), "/../genozip-official/bench/rep.bam").into());
    let buf = std::fs::read(&path)?;
    let data = parse_bam(&buf)?;
    let recs = &data.records;

    // 按 grz 记录大小公式累计切 ~4MB vblock（与管线同粒度）
    let mut chunks: Vec<(usize, usize)> = Vec::new();
    let mut start = 0usize;
    let mut acc = 0usize;
    for (i, r) in recs.iter().enumerate() {
        let sz = 32 + r.read_name.len() + 4 * r.cigar.len()
            + (r.seq.len() + 1) / 2 + r.qual.len() + r.tags.len();
        if acc + sz > 4 * 1024 * 1024 && i > start {
            chunks.push((start, i - start));
            start = i;
            acc = 0;
        }
        acc += sz;
    }
    chunks.push((start, recs.len() - start));
    eprintln!("records={} chunks={}", recs.len(), chunks.len());

    let mut total_blob = 0usize;
    let mut total_lzma = 0usize;
    let mut total_bsc = 0usize;
    let mut dict_total = 0usize;
    let mut index_total = 0usize;
    let mut rt_fail = 0usize;

    for &(st, cnt) in &chunks {
        let seqs: Vec<&[u8]> = recs[st..st + cnt].iter().map(|r| r.seq.as_slice()).collect();
        let (dict, index) = build_dedup(&seqs);
        let blob = serialize_dedup(&dict, &index);
        total_blob += blob.len();
        dict_total += dict.len();
        index_total += index.len() as usize;
        total_lzma += Compressor::Lzma.encode(&blob, 6)?.len();
        total_bsc += Compressor::Bsc.encode(&blob, 6)?.len();

        // 往返自检
        let (d2, i2) = deserialize_dedup(&blob).expect("反序列化");
        let back = rebuild_dedup(&d2, &i2);
        for (ri, orig) in seqs.iter().enumerate() {
            let b = &back[ri];
            if b.len() < orig.len() || &b[..orig.len()] != *orig {
                rt_fail += 1;
            }
        }
    }

    println!("字典条数合计={dict_total}  索引条数合计={index_total}  表示 raw={total_blob}");
    println!("往返失败={rt_fail}");
    println!(
        "去重模型+lzma = {total_lzma} B  vs 基线 {LZMA_BASELINE:.0} B  ({:+.1}%)",
        100.0 * (total_lzma as f64 - LZMA_BASELINE) / LZMA_BASELINE
    );
    println!(
        "去重模型+bsc  = {total_bsc} B  vs 基线 {LZMA_BASELINE:.0} B  ({:+.1}%)",
        100.0 * (total_bsc as f64 - LZMA_BASELINE) / LZMA_BASELINE
    );
    Ok(())
}
