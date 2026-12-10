//! QUAL 编码天花板探测（路线 B 可行性实验）。
//!
//! 现状：QUAL = pack_columns 后 Delta（逐字节差分）+ bzip2，约 21×。
//! 本实验测是否还有空间：
//!   A 现状：delta + bzip2
//!   B 原始（不 delta）+ 最优压缩器   —— delta 到底有没有用？
//!   C delta + 最优压缩器            —— bzip2 是不是最优？
//!   D delta 二阶 + 最优              —— 再差分一层？
//!   E 逐记录 delta（记录边界重置）+ 最优 —— 消除跨记录边界噪声？
//!
//! 用法：cargo run --release --example qual_probe -- <rep.bam>

use genozip_rs::compress::Compressor;
use genozip_rs::parse::bam::parse_bam;
use genozip_rs::parse::pack_columns;

fn delta(data: &[u8]) -> Vec<u8> {
    let mut out = Vec::with_capacity(data.len());
    let mut prev = 0u8;
    for &b in data {
        out.push(b.wrapping_sub(prev));
        prev = b;
    }
    out
}

fn best(data: &[u8]) -> (usize, &'static str) {
    let mut best = (usize::MAX, "?");
    for (name, c, lvl) in [
        ("lzma", Compressor::Lzma, 9u32),
        ("brotli", Compressor::Brotli, 9),
        ("bzip2", Compressor::Bzip2, 9),
    ] {
        if let Ok(enc) = c.encode(data, lvl) {
            if enc.len() < best.0 {
                best = (enc.len(), name);
            }
        }
    }
    best
}

fn main() {
    let path = std::env::args().nth(1).expect("用法: qual_probe <rep.bam>");
    let bgzf = std::fs::read(&path).expect("读取失败");
    let data = parse_bam(&bgzf).expect("parse_bam");
    let all_records = &data.records;
    // 限制记录数提速（方向性信号足够；压缩器在 MB 级数据上慢）
    let limit = std::env::var("QUAL_PROBE_LIMIT").ok().and_then(|s| s.parse().ok()).unwrap_or(100_000);
    let records = if all_records.len() > limit { &all_records[..limit] } else { all_records };
    println!("records: {}（限制 {}）", records.len(), limit);

    let quals: Vec<&[u8]> = records.iter().map(|r| r.qual.as_slice()).collect();
    let raw_total: usize = quals.iter().map(|q| q.len()).sum();
    let packed = pack_columns(&quals);
    println!("QUAL 原始字节: {}（均 {:.1} B/记录）", raw_total, raw_total as f64 / records.len() as f64);
    println!("pack_columns 后: {}", packed.len());

    // A 现状：delta + bzip2
    let d = delta(&packed);
    let comp_a = Compressor::Bzip2.encode(&d, 9).expect("A").len();
    // B 原始 + 最优
    let (comp_b, nb) = best(&packed);
    // C delta + 最优
    let (comp_c, nc) = best(&d);
    // D delta 二阶 + 最优
    let d2 = delta(&d);
    let (comp_d, nd) = best(&d2);
    // E 逐记录 delta（每条记录内差分，边界重置 prev=0）后 pack
    let quals_delta_per_rec: Vec<Vec<u8>> = records
        .iter()
        .map(|r| {
            let mut out = Vec::with_capacity(r.qual.len());
            let mut prev = 0u8;
            for &b in &r.qual {
                out.push(b.wrapping_sub(prev));
                prev = b;
            }
            out
        })
        .collect();
    let refs_e: Vec<&[u8]> = quals_delta_per_rec.iter().map(|v| v.as_slice()).collect();
    let packed_e = pack_columns(&refs_e);
    let (comp_e, ne) = best(&packed_e);

    println!("\n=== QUAL 编码对比 ===");
    let rel = |c: usize| format!("{:+.1}%", (c as f64 / comp_a as f64 - 1.0) * 100.0);
    println!("A 现状 delta+bzip2:        {:>8}  （基准，{:.1}×）", comp_a, packed.len() as f64 / comp_a as f64);
    println!("B 原始+最优({:<6}):        {:>8}  {}  ← delta 有用吗", nb, comp_b, rel(comp_b));
    println!("C delta+最优({:<6}):       {:>8}  {}  ← bzip2 最优吗", nc, comp_c, rel(comp_c));
    println!("D delta二阶+最优({:<6}):   {:>8}  {}", nd, comp_d, rel(comp_d));
    println!("E 逐记录delta+最优({:<6}): {:>8}  {}  ← 边界重置有用吗", ne, comp_e, rel(comp_e));
}