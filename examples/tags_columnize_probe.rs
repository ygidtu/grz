//! TAGS 列式化可行性验证（路线 B 办法1 的前置实验）。
//!
//! 问题：当前 TAGS = 每记录原始 tag 字节拼接（pack_columns）→ bzip2，已压 48×。
//! "按 tag 类型分列"能否压得更好？本实验对比三种组织：
//!   A 现状：每记录 tag 字节原样拼接
//!   C 局部排序：每记录内 tag 按名排序后拼接
//!   B 完全列式：全记录按 tag 类型分列（存在性位图 + 每类型值列）
//! 并检查 tag 顺序在记录间是否一致（决定列式化是否丢序信息）。
//!
//! 用法：cargo run --release --example tags_columnize_probe -- <rep.bam>

use genozip_rs::compress::Compressor;
use genozip_rs::parse::bam::parse_bam;
use genozip_rs::parse::pack_columns;
use genozip_rs::varint;
use std::collections::HashMap;

/// 单个 tag：(name[2], type[1], value 字节)
type Tag = ([u8; 2], u8, Vec<u8>);

/// 拆分原始 tag 字节为 (name[2], type[1], value) 三元组
fn split_tags(blob: &[u8]) -> Vec<Tag> {
    let mut out = Vec::new();
    let mut o = 0usize;
    while o + 3 <= blob.len() {
        let name = [blob[o], blob[o + 1]];
        let typ = blob[o + 2];
        let vs = o + 3;
        let ve = match typ {
            b'c' | b'C' => vs + 1,
            b's' | b'S' => vs + 2,
            b'i' | b'I' | b'f' => vs + 4,
            b'Z' | b'H' => {
                let mut p = vs;
                while p < blob.len() && blob[p] != 0 {
                    p += 1;
                }
                (p + 1).min(blob.len())
            }
            b'B' => {
                if vs + 5 > blob.len() {
                    break;
                }
                let etype = blob[vs];
                let count =
                    u32::from_le_bytes([blob[vs + 1], blob[vs + 2], blob[vs + 3], blob[vs + 4]]) as usize;
                let esz = match etype {
                    b'c' | b'C' => 1,
                    b's' | b'S' => 2,
                    b'i' | b'I' | b'f' => 4,
                    _ => 1,
                };
                vs + 5 + count * esz
            }
            _ => break,
        };
        if ve > blob.len() {
            break;
        }
        out.push((name, typ, blob[vs..ve].to_vec()));
        o = ve;
    }
    out
}

fn name_str(n: &[u8; 2]) -> String {
    String::from_utf8_lossy(n).to_string()
}

fn main() {
    let path = std::env::args().nth(1).expect("用法: tags_columnize_probe <rep.bam>");
    let bgzf = std::fs::read(&path).expect("读取失败");
    let data = parse_bam(&bgzf).expect("parse_bam 失败");
    let records = &data.records;
    println!("records: {}", records.len());

    let blobs: Vec<&[u8]> = records.iter().map(|r| r.tags.as_slice()).collect();
    let all: Vec<Vec<Tag>> = blobs.iter().map(|b| split_tags(b)).collect();

    // tag 顺序一致性检查：前 2000 条记录的 tag 名序列是否相同模式
    let mut order_variants: HashMap<String, usize> = HashMap::new();
    for tags in all.iter().take(2000) {
        let seq: String = tags.iter().map(|(n, _, _)| name_str(n)).collect::<Vec<_>>().join(",");
        *order_variants.entry(seq).or_default() += 1;
    }
    println!("前 2000 条记录的 tag 顺序模式数: {}（1=顺序完全一致）", order_variants.len());
    let mut ov: Vec<_> = order_variants.iter().collect();
    ov.sort_by_key(|(_, c)| std::cmp::Reverse(**c));
    for (seq, c) in ov.iter().take(3) {
        println!("  {} 条: [{}]", c, if seq.len() > 60 { &seq[..60] } else { seq });
    }

    // 编码 A：现状（每记录原始字节拼接）
    let enc_a = pack_columns(&blobs);
    let comp_a = Compressor::Bzip2.encode(&enc_a, 9).expect("bzip2 A");

    // 编码 C：局部按名排序
    let mut blobs_c: Vec<Vec<u8>> = Vec::with_capacity(all.len());
    for tags in &all {
        let mut sorted = tags.clone();
        sorted.sort_by_key(|t| t.0);
        let mut buf = Vec::new();
        for (name, typ, val) in &sorted {
            buf.extend_from_slice(name);
            buf.push(*typ);
            buf.extend_from_slice(val);
        }
        blobs_c.push(buf);
    }
    let refs_c: Vec<&[u8]> = blobs_c.iter().map(|v| v.as_slice()).collect();
    let enc_c = pack_columns(&refs_c);
    let comp_c = Compressor::Bzip2.encode(&enc_c, 9).expect("bzip2 C");

    // 编码 B：完全列式（按类型分列）
    let mut vocab: Vec<[u8; 2]> = Vec::new();
    let mut vidx: HashMap<[u8; 2], usize> = HashMap::new();
    for tags in &all {
        for (name, _, _) in tags {
            vidx.entry(*name).or_insert_with(|| {
                vocab.push(*name);
                vocab.len() - 1
            });
        }
    }
    assert!(vocab.len() <= 64, "tag 类型 {} 种 > 64，位图需扩展", vocab.len());
    let masks: Vec<u64> = all
        .iter()
        .map(|tags| {
            let mut m = 0u64;
            for (name, _, _) in tags {
                m |= 1u64 << vidx[name];
            }
            m
        })
        .collect();
    let mut enc_b = Vec::new();
    for &m in &masks {
        varint::write_varint(&mut enc_b, m);
    }
    for vi in 0..vocab.len() {
        let bit = 1u64 << vi;
        for (ri, tags) in all.iter().enumerate() {
            if masks[ri] & bit == 0 {
                continue;
            }
            if let Some((_, typ, val)) = tags.iter().find(|t| vidx[&t.0] == vi) {
                if *typ == b'Z' || *typ == b'H' || *typ == b'B' {
                    varint::write_varint(&mut enc_b, val.len() as u64);
                }
                enc_b.extend_from_slice(val);
            }
        }
    }
    let comp_b = Compressor::Bzip2.encode(&enc_b, 9).expect("bzip2 B");

    // 对比
    let raw_total: usize = blobs.iter().map(|b| b.len()).sum();
    println!("\n=== TAGS 编码对比（bzip2 -9）===");
    println!(
        "raw tag 字节: {}（均 {:.1} B/记录），vocab {} 种: {:?}",
        raw_total,
        raw_total as f64 / records.len() as f64,
        vocab.len(),
        vocab.iter().map(name_str).collect::<Vec<_>>()
    );
    println!("A 现状(按记录拼接): raw {} → comp {}", enc_a.len(), comp_a.len());
    println!("C 局部按名排序:     raw {} → comp {}", enc_c.len(), comp_c.len());
    println!("B 完全列式(按类型): raw {} → comp {}", enc_b.len(), comp_b.len());
    println!("\nB vs A: {:+.1}%   C vs A: {:+.1}%",
        (comp_b.len() as f64 / comp_a.len() as f64 - 1.0) * 100.0,
        (comp_c.len() as f64 / comp_a.len() as f64 - 1.0) * 100.0);
    println!("（负 = 更省；B 未含记录内 tag 序信息，实现时需补，开销预计很小）");
}