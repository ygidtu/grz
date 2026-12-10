//! READ_NAME 编码天花板探测（路线 B 可行性实验）。
//!
//! 现状：read_name 原始字节（含 NUL/填充）拼接 → lzma，约 9.3×。
//! 本实验测重构编码能省多少：
//!   A 现状：原始字节（含 NUL/填充）
//!   B 去 NUL/填充（纯名字字符串）
//!   C 去公共前缀，只存数字部分（字符串）
//!   D 数字部分转二进制 u32
//!   E = C/D + 利用 ~50% 重复（paired 同名）
//! 每种取 lzma/brotli/bzip2 最优，对比压缩后体积。
//!
//! 用法：cargo run --release --example readname_probe -- <rep.bam>

use genozip_rs::compress::Compressor;
use genozip_rs::parse::bam::parse_bam;
use genozip_rs::parse::pack_columns;
use genozip_rs::varint;

fn best_compress(data: &[u8]) -> (usize, &'static str) {
    let mut best = (usize::MAX, "?");
    for (name, c) in [
        ("lzma", Compressor::Lzma),
        ("brotli", Compressor::Brotli),
        ("bzip2", Compressor::Bzip2),
    ] {
        for lvl in [9u32, 11] {
            if let Ok(enc) = c.encode(data, lvl) {
                if enc.len() < best.0 {
                    best = (enc.len(), name);
                }
                break; // brotli 11 对 lzma/bzip2 无意义，但无害
            }
        }
    }
    best
}

fn main() {
    let path = std::env::args().nth(1).expect("用法: readname_probe <rep.bam>");
    let bgzf = std::fs::read(&path).expect("读取失败");
    let data = parse_bam(&bgzf).expect("parse_bam");
    let records = &data.records;
    println!("records: {}", records.len());

    // A：原始字节（grz 现状存储形态）
    let raw_refs: Vec<&[u8]> = records.iter().map(|r| r.read_name.as_slice()).collect();
    let enc_a = pack_columns(&raw_refs);

    // 解析每个名字：去 NUL/填充 → 公共前缀 + 数字
    let mut cleaned: Vec<&str> = Vec::with_capacity(records.len());
    let mut numbers: Vec<u32> = Vec::with_capacity(records.len());
    let mut num_strs: Vec<String> = Vec::with_capacity(records.len());
    let mut prefix_samples: Vec<String> = Vec::new();
    for r in records {
        // 去结尾 NUL 及填充
        let end = r.read_name.iter().position(|&b| b == 0).unwrap_or(r.read_name.len());
        let s = std::str::from_utf8(&r.read_name[..end]).unwrap_or("");
        cleaned.push(s);
        // 拆公共前缀（以 '.' 分隔）与数字
        if let Some(dot) = s.rfind('.') {
            if prefix_samples.len() < 5 {
                prefix_samples.push(s[..=dot].to_string());
            }
            let num_s = &s[dot + 1..];
            num_strs.push(num_s.to_string());
            numbers.push(num_s.parse().unwrap_or(0));
        } else {
            num_strs.push(s.to_string());
            numbers.push(0);
        }
    }
    println!("前缀样本: {:?}", prefix_samples);

    // B：纯名字字符串（去 NUL/填充）
    let b_refs: Vec<&[u8]> = cleaned.iter().map(|s| s.as_bytes()).collect();
    let enc_b = pack_columns(&b_refs);

    // C：只存数字部分（字符串）
    let c_refs: Vec<&[u8]> = num_strs.iter().map(|s| s.as_bytes()).collect();
    let enc_c = pack_columns(&c_refs);

    // D：数字二进制 u32（小端）
    let mut enc_d = Vec::with_capacity(numbers.len() * 4 + 8);
    varint::write_varint(&mut enc_d, numbers.len() as u64);
    for &n in &numbers {
        enc_d.extend_from_slice(&n.to_le_bytes());
    }

    // E：数字排序去重 + 原序号索引（利用重复）——简化：dict + 索引
    // 构建唯一数字字典，每记录存字典索引
    let mut dict: Vec<u32> = numbers.clone();
    dict.sort_unstable();
    dict.dedup();
    let mut enc_e = Vec::new();
    varint::write_varint(&mut enc_e, dict.len() as u64);
    for &n in &dict {
        enc_e.extend_from_slice(&n.to_le_bytes());
    }
    // 每记录的字典索引（delta 编码：相邻记录索引差通常小——paired 相邻）
    let mut prev = 0i64;
    for &n in &numbers {
        let idx = dict.binary_search(&n).unwrap_or(0) as i64;
        varint::write_varint(&mut enc_e, (idx - prev).unsigned_abs() << 1 | (idx >= prev) as u64);
        prev = idx;
    }

    let raw_names: usize = cleaned.iter().map(|s| s.len()).sum();
    println!("\n纯名字总字节: {}（均 {:.1} B/名）", raw_names, raw_names as f64 / records.len() as f64);

    // A 基准
    let (comp_a, cname_a) = best_compress(&enc_a);
    println!("\n=== READ_NAME 编码对比（取最优压缩器）===");
    println!(
        "{:<28} raw {:>9} → comp {:>8}  ({})  （基准）",
        "A 现状(原始字节)", enc_a.len(), comp_a, cname_a
    );
    let rel = |comp: usize| format!("{:+.1}%", (comp as f64 / comp_a as f64 - 1.0) * 100.0);
    let (cb, nb) = best_compress(&enc_b);
    println!("{:<28} raw {:>9} → comp {:>8}  ({})  {}", "B 去NUL/填充", enc_b.len(), cb, nb, rel(cb));
    let (cc, nc) = best_compress(&enc_c);
    println!("{:<28} raw {:>9} → comp {:>8}  ({})  {}", "C 只存数字(字符串)", enc_c.len(), cc, nc, rel(cc));
    let (cd, nd) = best_compress(&enc_d);
    println!("{:<28} raw {:>9} → comp {:>8}  ({})  {}", "D 数字二进制u32", enc_d.len(), cd, nd, rel(cd));
    let (ce, ne) = best_compress(&enc_e);
    println!("{:<28} raw {:>9} → comp {:>8}  ({})  {}", "E 字典+delta索引", enc_e.len(), ce, ne, rel(ce));
}