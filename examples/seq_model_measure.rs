//! SEQ 专用模型测量：BAM SEQ nibble 流 × order-k 自适应上下文模型 → 交叉熵（理想码长）。
//!
//! 对照基线（rep.bam 实测，探针口径）：现状 4bit+LZMA = 2,876,244 B ≈ 0.503 bits/碱基。
//! 用法：cargo run --release --example seq_model_measure -- <file.bam>

use genozip_rs::dnamodel::CtxModel;
use genozip_rs::parse::bam::parse_bam;

const SEQ_TABLE: &[u8; 16] = b"=ACMGRSVTWYHKDBN";

fn nibbles(recs: &genozip_rs::parse::bam::BamData) -> Vec<u8> {
    let mut v = Vec::with_capacity(recs.records.len() * 64);
    for r in &recs.records {
        for &b in &r.seq {
            v.push(SEQ_TABLE.iter().position(|&c| c == b).unwrap_or(15) as u8);
        }
    }
    v
}

fn run_model(stream: &[u8], order: usize) -> f64 {
    let mut m = CtxModel::new(order);
    let mut hist = 0u32;
    let mut bits = 0f64;
    for &s in stream {
        bits += m.observe(&mut hist, s as usize);
    }
    bits
}

fn main() -> Result<(), Box<dyn std::error::Error>> {
    let path = std::env::args().nth(1).unwrap_or_else(|| {
        concat!(env!("CARGO_MANIFEST_DIR"), "/../genozip-official/bench/rep.bam").into()
    });
    let buf = std::fs::read(&path)?;
    let data = parse_bam(&buf)?;
    let stream = nibbles(&data);
    let n = stream.len();
    eprintln!("nibbles={n}（整文件流）");

    // 对照：现状 4bit+LZMA（探针实测）
    const LZMA_BYTES: f64 = 2_876_244.0;
    println!(
        "{:<8}{:>16}{:>14}{:>16}{:>10}",
        "order", "cross_entropy_B", "bits/base", "ideal_vs_lzma", ""
    );
    for order in [1, 2, 3, 4] {
        let bits = run_model(&stream, order);
        let bytes = bits / 8.0;
        println!(
            "{:<8}{:>16.0}{:>14.4}{:>15.1}%  (lzma {LZMA_BYTES:.0} B)",
            order,
            bytes,
            bits / n as f64,
            100.0 * (bytes - LZMA_BYTES) / LZMA_BYTES
        );
    }

    // 管线粒度对照：按 ~4MB 输入分块（模型每块重置，与逐 VBlock 压缩同口径）
    eprintln!("\n分块口径（~4MB/块，模型每块重置）：");
    let mut chunks: Vec<&[u8]> = Vec::new();
    // 以记录累计近似分块：每块碱基数 ≈ 4MB 输入对应的碱基量（rep.bam: 4MB≈24.4k 条≈1.43M 碱基）
    let chunk_bases = 1_430_000usize;
    let mut off = 0;
    while off < n {
        let end = (off + chunk_bases).min(n);
        chunks.push(&stream[off..end]);
        off = end;
    }
    eprintln!("chunks={}", chunks.len());
    for order in [1, 2, 3, 4] {
        let bits: f64 = chunks.iter().map(|c| run_model(c, order)).sum();
        let bytes = bits / 8.0;
        println!(
            "order={order}  cross_entropy={bytes:.0} B  bits/base={:.4}  vs_lzma={:+.1}%",
            bits / n as f64,
            100.0 * (bytes - LZMA_BYTES) / LZMA_BYTES
        );
    }
    Ok(())
}
