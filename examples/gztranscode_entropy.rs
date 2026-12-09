//! G2 追加实验：token 流的条件熵测量——判定上下文建模（CM/DMC）路线有没有肉。
//!
//! 问题：genozip 1.67MB 低于"通用压缩地板"~3MB，必是对 token 流做了上下文
//! 建模。本实验测 dist_sym / len_sym 序列的经验条件熵：
//!   H0 = 无条件熵；H1 = H(X|前一符号)；H2 = H(X|前两符号)
//! 若 H2 << H0 → 符号可从历史预测 → CM 有肉（值得立项）；
//! 若 H2 ≈ H0 → 历史无预测力 → genozip 优势是结构性的，搁置有据。
//!
//! 用法：cargo run --release --example gztranscode_entropy -- <file.gz>
#![allow(dead_code, unused_imports, unused_variables, unused_mut, clippy::unnecessary_cast, clippy::needless_range_loop, clippy::for_kv_map)]

// 解析层（与 probe 相同，从 gztranscode_probe 提取）
include!("inc/gztranscode_parse_inc.rs");

fn main() {
    let path = std::env::args().nth(1).expect("用法: gztranscode_entropy <file.gz>");
    let raw = std::fs::read(&path).expect("读取失败");

    // 容器解析（同 size_exp）
    let mut pos = 0usize;
    let mut dist_seq: Vec<u16> = Vec::new();
    let mut len_seq: Vec<u16> = Vec::new();
    let mut lenx_seq: Vec<u8> = Vec::new();
    let mut distx_seq: Vec<u8> = Vec::new();
    while pos < raw.len() {
        if raw[pos] != 0x1f || pos + 2 > raw.len() || raw[pos + 1] != 0x8b {
            eprintln!("gzip 魔数不符 @ {pos}");
            std::process::exit(1);
        }
        let flg = raw[pos + 3];
        let mut hlen = 10usize;
        if flg & 4 != 0 {
            let xlen = u16::from_le_bytes([raw[pos + hlen + 1], raw[pos + hlen]]) as usize;
            hlen += 2 + xlen;
        }
        if flg & 8 != 0 {
            while pos + hlen < raw.len() && raw[pos + hlen] != 0 { hlen += 1; }
            hlen += 1;
        }
        if flg & 16 != 0 {
            while pos + hlen < raw.len() && raw[pos + hlen] != 0 { hlen += 1; }
            hlen += 1;
        }
        if flg & 2 != 0 { hlen += 2; }
        let stream_start = pos + hlen;
        let mut br = BitReader::new(&raw[stream_start..]);
        loop {
            match parse_block(&mut br) {
                Some(b) => {
                    let last = b.bfinal;
                    for t in &b.tokens {
                        if let Token::Match(sym, le, dsym, de) = t {
                            len_seq.push(*sym);
                            lenx_seq.push(*le as u8);
                            dist_seq.push(*dsym);
                            distx_seq.push(*de as u8);
                        }
                    }
                    if last { break; }
                }
                None => { eprintln!("块解析失败"); std::process::exit(1); }
            }
        }
        br.align_byte();
        pos = stream_start + br.pos + 8;
    }
    println!("match 数: {}", dist_seq.len());

    // 条件熵：H_k = H(X_t | X_{t-1}, ..., X_{t-k})
    // 经验估计：按上下文分组，组内算熵，按组大小加权
    fn cond_entropy(seq: &[u16], order: usize) -> f64 {
        use std::collections::HashMap;
        let n = seq.len();
        if n <= order { return 0.0; }
        // 上下文 → (符号 → 计数)
        let maxv = seq.iter().max().map_or(32, |&m| m as usize + 1);
        let mut ctx_map: HashMap<Vec<u16>, Vec<u32>> = HashMap::new();
        for w in order..n {
            let ctx: Vec<u16> = seq[w - order..w].to_vec();
            let entry = ctx_map.entry(ctx).or_insert_with(|| vec![0u32; maxv]);
            entry[seq[w] as usize] += 1;
        }
        let mut total = 0f64;
        let mut count = 0u64;
        for (_, counts) in &ctx_map {
            let sum: u32 = counts.iter().sum();
            if sum == 0 { continue; }
            let mut h = 0f64;
            for &c in counts {
                if c > 0 {
                    let p = c as f64 / sum as f64;
                    h -= p * p.log2();
                }
            }
            total += h * sum as f64;
            count += sum as u64;
        }
        total / count as f64
    }

    for (name, seq) in [("dist_sym", &dist_seq), ("len_sym", &len_seq)] {
        let h0 = cond_entropy(seq, 0);
        let h1 = cond_entropy(seq, 1);
        let h2 = cond_entropy(seq, 2);
        let n = seq.len();
        println!(
            "{name}: H0={h0:.3}  H1={h1:.3}  H2={h2:.3} bit/sym  （n={n}）"
        );
        println!(
            "  → 上下文压缩潜力: H0→H2 省 {:.1}% ；按 {} token 计 ≈ 省 {} KB（原始序列）",
            (h0 - h2) / h0.max(1e-9) * 100.0,
            n,
            (h0 - h2) * n as f64 / 8.0 / 1024.0
        );
    }
    // extra bits 的熵（应接近均匀 = 不可压，验证"墙"）
    fn entropy_u8(seq: &[u8]) -> f64 {
        let mut counts = [0u64; 256];
        for &v in seq { counts[v as usize] += 1; }
        let n = seq.len() as f64;
        let mut h = 0f64;
        for &c in &counts {
            if c > 0 {
                let p = c as f64 / n;
                h -= p * p.log2();
            }
        }
        h
    }
    println!(
        "len_extra: 熵 {:.3} bit（均匀上限 {:.3}）  dist_extra: 熵 {:.3} bit（均匀上限 {:.3}）",
        entropy_u8(&lenx_seq), 6.0f64.log2(),
        entropy_u8(&distx_seq), 16.0f64.log2(),
    );
}