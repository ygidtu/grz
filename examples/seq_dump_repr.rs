//! SEQ 表示对比 dumper：隔离"表示"这一个变量。
//! 把同一批记录的 SEQ 按三种表示落盘，后续用同一压缩器(xz)压、对比：
//!   ascii  = 现状：每碱基 1 字节（grz 把 BAM 4-bit 解成 ASCII）
//!   bit2   = genozip ACGT：A/C/G/T → 2bit，4 碱基/字节（仅纯 ACGT 记录）
//!   bit4   = BAM 原生 4-bit（IUPAC 16 码，2 碱基/字节，稳健兜底）
//! 长度列各自独立（与 grz pack_columns 结构一致），保证无损可还原。
//!
//! 用法: cargo run --release --example seq_dump_repr -- <in.bam> <outdir>

use genozip_rs::parse::bam::parse_bam;
use genozip_rs::parse::pack_columns;
use std::io::Write;

/// BAM 原生 4-bit IUPAC 表（与 bam.rs SEQ_TABLE 一致）
const SEQ_TABLE: &[u8; 16] = b"=ACMGRSVTWYHKDBN";

fn base_to_nib(b: u8) -> Option<u8> {
    SEQ_TABLE.iter().position(|&c| c == b).map(|p| p as u8)
}
/// ACGT → 2bit 值；非 ACGT 返回 None
fn acgt_to_2bit(b: u8) -> Option<u8> {
    match b { b'A' => Some(0), b'C' => Some(1), b'G' => Some(2), b'T' => Some(3), _ => None }
}

fn pack2(seqs: &[Vec<u8>]) -> Vec<Vec<u8>> {
    seqs.iter().map(|s| {
        let mut out = vec![0u8; s.len().div_ceil(4)];
        for (i, &b) in s.iter().enumerate() {
            let v = acgt_to_2bit(b).expect("2-bit 要求纯 ACGT");
            out[i / 4] |= v << ((3 - i % 4) * 2);
        }
        out
    }).collect()
}

fn pack4(seqs: &[Vec<u8>]) -> Vec<Vec<u8>> {
    seqs.iter().map(|s| {
        let mut out = vec![0u8; s.len().div_ceil(2)];
        for (i, &b) in s.iter().enumerate() {
            let nib = base_to_nib(b).unwrap_or(15);
            out[i / 2] |= nib << ((1 - i % 2) * 4);
        }
        out
    }).collect()
}

fn main() {
    let path = std::env::args().nth(1).expect("用法: seq_dump_repr <in.bam> <outdir>");
    let outdir = std::env::args().nth(2).expect("用法: seq_dump_repr <in.bam> <outdir>");
    std::fs::create_dir_all(&outdir).unwrap();

    let bgzf = std::fs::read(&path).expect("读取失败");
    let data = parse_bam(&bgzf).expect("parse_bam");
    let records = &data.records;
    eprintln!("records: {}", records.len());

    let all_seqs: Vec<Vec<u8>> = records.iter().map(|r| r.seq.clone()).collect();

    // 只保留纯 ACGT 记录，让 ASCII/2bit/4bit 落在【同一批记录】上——公平三方对比。
    let seqs: Vec<Vec<u8>> = all_seqs
        .into_iter()
        .filter(|s| s.iter().all(|&b| acgt_to_2bit(b).is_some()))
        .collect();
    eprintln!("纯ACGT记录: {}（已剔除非ACGT，保证三种表示同记录集）", seqs.len());

    let dump = |name: &str, bytes: &[u8]| {
        std::fs::File::create(format!("{outdir}/{name}")).unwrap().write_all(bytes).unwrap();
        eprintln!("  {name}: {} B", bytes.len());
    };

    // ASCII（现状）
    let ascii_refs: Vec<&[u8]> = seqs.iter().map(|v| v.as_slice()).collect();
    dump("seq_ascii.bin", &pack_columns(&ascii_refs));

    // 2-bit（genozip ACGT）
    let p2 = pack2(&seqs);
    let p2_refs: Vec<&[u8]> = p2.iter().map(|v| v.as_slice()).collect();
    dump("seq_bit2.bin", &pack_columns(&p2_refs));

    // 4-bit（IUPAC 稳健兜底）
    let p4 = pack4(&seqs);
    let p4_refs: Vec<&[u8]> = p4.iter().map(|v| v.as_slice()).collect();
    dump("seq_bit4.bin", &pack_columns(&p4_refs));
}