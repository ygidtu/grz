//! SEQ 编码天花板探测（路线 B：最大段 34%）。
//!
//! 现状：SEQ = ASCII（1 字节/碱基，grz 把 BAM 原生 4-bit 解成 ASCII）+ lzma，约 16×。
//! 疑点：ASCII 比 BAM 原生 4-bit 膨胀 2×。打包回去 + 压缩会更好还是更差？
//!   （2-bit 打包会破坏字节对齐的重复串，lzma 可能反而压不动——需实测）
//!   A 现状：ASCII + 最优压缩器
//!   B 4-bit 打包（IUPAC 16 码，无损）+ 最优
//!   C 2-bit 打包（仅 ACGT；含歧义码的记录回退 ASCII）+ 最优
//! 并报告碱基组成（歧义码占比）。
//!
//! 用法：cargo run --release --example seq_probe -- <rep.bam> [limit]

use genozip_rs::compress::Compressor;
use genozip_rs::parse::bam::parse_bam;
use genozip_rs::parse::pack_columns;
use std::collections::HashMap;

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

// BAM 原生 4-bit → IUPAC 字符表（与 bam.rs SEQ_TABLE 一致）
const SEQ_TABLE: &[u8; 16] = b"=ACMGRSVTWYHKDBN";
fn base_to_nib(b: u8) -> u8 {
    SEQ_TABLE.iter().position(|&c| c == b).unwrap_or(15) as u8
}

fn main() {
    let path = std::env::args().nth(1).expect("用法: seq_probe <rep.bam> [limit]");
    let limit: usize = std::env::args().nth(2).and_then(|s| s.parse().ok()).unwrap_or(100_000);
    let bgzf = std::fs::read(&path).expect("读取失败");
    let data = parse_bam(&bgzf).expect("parse_bam");
    let all = &data.records;
    let records = if all.len() > limit { &all[..limit] } else { all };
    println!("records: {}", records.len());

    // 碱基组成
    let mut comp: HashMap<u8, usize> = HashMap::new();
    for r in records {
        for &b in &r.seq {
            *comp.entry(b).or_default() += 1;
        }
    }
    let total_bases: usize = comp.values().sum();
    let mut comp_vec: Vec<_> = comp.iter().collect();
    comp_vec.sort_by_key(|(_, c)| std::cmp::Reverse(**c));
    println!("碱基组成:");
    for (b, c) in comp_vec.iter().take(8) {
        println!("  '{}': {:.2}%", **b as char, **c as f64 / total_bases as f64 * 100.0);
    }
    let acgt = comp.get(&b'A').unwrap_or(&0) + comp.get(&b'C').unwrap_or(&0) + comp.get(&b'G').unwrap_or(&0) + comp.get(&b'T').unwrap_or(&0);
    println!("  ACGT 占比: {:.2}%（歧义/N 占 {:.2}%）", acgt as f64 / total_bases as f64 * 100.0, (total_bases - acgt) as f64 / total_bases as f64 * 100.0);

    // A：ASCII 现状
    let ascii_refs: Vec<&[u8]> = records.iter().map(|r| r.seq.as_slice()).collect();
    let enc_a = pack_columns(&ascii_refs);
    // B：4-bit 打包（IUPAC，无损全码）
    let packed4: Vec<Vec<u8>> = records
        .iter()
        .map(|r| {
            let mut out = vec![0u8; r.seq.len().div_ceil(2)];
            for (i, &b) in r.seq.iter().enumerate() {
                let nib = base_to_nib(b);
                out[i / 2] |= nib << ((1 - i % 2) * 4);
            }
            out
        })
        .collect();
    let p4_refs: Vec<&[u8]> = packed4.iter().map(|v| v.as_slice()).collect();
    let enc_b = pack_columns(&p4_refs);
    // C：2-bit 打包（仅 ACGT；含非 ACGT 的记录整条回退 ASCII 并标记）
    let mut packed2: Vec<Vec<u8>> = Vec::with_capacity(records.len());
    let mut n_fallback = 0usize;
    for r in records {
        let pure = r.seq.iter().all(|&b| matches!(b, b'A' | b'C' | b'G' | b'T'));
        if pure {
            let mut out = vec![0u8; r.seq.len().div_ceil(4)];
            for (i, &b) in r.seq.iter().enumerate() {
                let v: u8 = match b { b'A' => 0, b'C' => 1, b'G' => 2, _ => 3 };
                out[i / 4] |= v << ((3 - i % 4) * 2);
            }
            // 前缀标志 1=2bit 打包
            let mut framed = vec![1u8];
            framed.extend_from_slice(&out);
            packed2.push(framed);
        } else {
            n_fallback += 1;
            // 前缀标志 0=ASCII 回退
            let mut framed = vec![0u8];
            framed.extend_from_slice(&r.seq);
            packed2.push(framed);
        }
    }
    let p2_refs: Vec<&[u8]> = packed2.iter().map(|v| v.as_slice()).collect();
    let enc_c = pack_columns(&p2_refs);

    println!("\n=== SEQ 编码对比（100k 记录）===");
    println!("C 中回退 ASCII 的记录: {} / {}", n_fallback, records.len());
    let (ca, na) = best(&enc_a);
    let (cb, nb) = best(&enc_b);
    let (cc, nc) = best(&enc_c);
    println!("A 现状 ASCII:        raw {:>9} → comp {:>8} ({})  （基准）", enc_a.len(), ca, na);
    println!("B 4-bit 打包:        raw {:>9} → comp {:>8} ({})  {:+.1}%", enc_b.len(), cb, nb, (cb as f64 / ca as f64 - 1.0) * 100.0);
    println!("C 2-bit 打包(ACGT):  raw {:>9} → comp {:>8} ({})  {:+.1}%", enc_c.len(), cc, nc, (cc as f64 / ca as f64 - 1.0) * 100.0);
}