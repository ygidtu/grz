//! 把 grz 对 BAM 各 section 压缩器"实际收到的字节"落盘，供 libbsc(CM) vs LZMA/bzip2 对比。
//! 复刻 grz 真实路径：pack_columns → codec（SEQ/READ_NAME=raw，QUAL=delta，与 rep.bam info 一致）。
//!
//! 用法: cargo run --release --example dump_sections -- <rep.bam> <outdir>

use genozip_rs::parse::bam::parse_bam;
use genozip_rs::parse::pack_columns;
use std::io::Write;

/// grz Codec::Delta 的逐字节 wrapping_sub 差分（与 src/coder.rs 一致）。
fn delta(data: &[u8]) -> Vec<u8> {
    let mut out = Vec::with_capacity(data.len());
    let mut prev = 0u8;
    for &b in data {
        out.push(b.wrapping_sub(prev));
        prev = b;
    }
    out
}

fn main() {
    let path = std::env::args().nth(1).expect("用法: dump_sections <rep.bam> <outdir>");
    let outdir = std::env::args().nth(2).expect("用法: dump_sections <rep.bam> <outdir>");
    std::fs::create_dir_all(&outdir).unwrap();

    let bgzf = std::fs::read(&path).expect("读取失败");
    let data = parse_bam(&bgzf).expect("parse_bam");
    let records = &data.records;
    eprintln!("records: {}", records.len());

    let dump = |name: &str, bytes: &[u8]| {
        let p = format!("{outdir}/{name}");
        std::fs::File::create(&p).unwrap().write_all(bytes).unwrap();
        eprintln!("  {name}: {} B", bytes.len());
    };

    // SEQ：ASCII，codec=raw
    let seqs: Vec<&[u8]> = records.iter().map(|r| r.seq.as_slice()).collect();
    dump("seq.bin", &pack_columns(&seqs));

    // QUAL：codec=delta（rep.bam info 实测选 delta）
    let quals: Vec<&[u8]> = records.iter().map(|r| r.qual.as_slice()).collect();
    dump("qual_delta.bin", &delta(&pack_columns(&quals)));
    dump("qual_raw.bin", &pack_columns(&quals));

    // READ_NAME：codec=raw
    let rns: Vec<&[u8]> = records.iter().map(|r| r.read_name.as_slice()).collect();
    dump("readname.bin", &pack_columns(&rns));

    // TAGS：codec=raw（顺带）
    let tags: Vec<&[u8]> = records.iter().map(|r| r.tags.as_slice()).collect();
    dump("tags.bin", &pack_columns(&tags));
}