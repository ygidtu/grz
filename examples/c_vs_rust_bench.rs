//! C 后端(libdeflate) vs 纯 Rust(miniz_oxide via flate2) 直接对比：压缩/解压吞吐与压缩率。
//! 运行：cargo run --release --example c_vs_rust_bench -- <file>
use flate2::read::DeflateDecoder;
use flate2::write::DeflateEncoder;
use flate2::Compression;
use std::io::{Read, Write};
use std::time::Instant;

fn miniz_compress(d: &[u8], lv: u32) -> Vec<u8> {
    let mut e = DeflateEncoder::new(Vec::new(), Compression::new(lv));
    e.write_all(d).unwrap();
    e.finish().unwrap()
}
fn miniz_decompress(d: &[u8]) -> Vec<u8> {
    let mut x = DeflateDecoder::new(d);
    let mut o = Vec::new();
    x.read_to_end(&mut o).unwrap();
    o
}
fn ld_compress(d: &[u8], lv: i32) -> Vec<u8> {
    let l = libdeflater::CompressionLvl::new(lv).unwrap();
    let mut c = libdeflater::Compressor::new(l);
    let mut o = vec![0u8; c.deflate_compress_bound(d.len())];
    let n = c.deflate_compress(d, &mut o).unwrap();
    o.truncate(n);
    o
}
fn ld_decompress(d: &[u8], hint: usize) -> Vec<u8> {
    let mut x = libdeflater::Decompressor::new();
    let mut o = vec![0u8; hint];
    let n = x.deflate_decompress(d, &mut o).unwrap();
    o.truncate(n);
    o
}

fn main() {
    let path = std::env::args().nth(1).expect("usage: c_vs_rust_bench <file>");
    let data = std::fs::read(&path).unwrap();
    let mib = data.len() as f64 / 1e6;
    eprintln!("data = {} MB", data.len() >> 20);
    for lv in [1u32, 6, 9] {
        let t = Instant::now();
        let a = miniz_compress(&data, lv);
        let tm = t.elapsed();
        let t = Instant::now();
        let b = ld_compress(&data, lv as i32);
        let tl = t.elapsed();
        let t = Instant::now();
        let _ = miniz_decompress(&a);
        let dm = t.elapsed();
        let t = Instant::now();
        let _ = ld_decompress(&b, data.len());
        let dl = t.elapsed();
        eprintln!(
            "level {lv}: 压缩 miniz {:5.2}s({:5.1} MiB/s) {:>9}B | libdeflate {:5.2}s({:5.1} MiB/s) {:>9}B | 压缩加速 {:.2}x, 大小 {:+.2}%",
            tm.as_secs_f64(), mib / tm.as_secs_f64(), a.len(),
            tl.as_secs_f64(), mib / tl.as_secs_f64(), b.len(),
            tm.as_secs_f64() / tl.as_secs_f64(),
            (b.len() as f64 - a.len() as f64) / a.len() as f64 * 100.0
        );
        eprintln!(
            "         解压 miniz {:5.2}s({:5.1} MiB/s) | libdeflate {:5.2}s({:5.1} MiB/s) | 解压加速 {:.2}x",
            dm.as_secs_f64(), mib / dm.as_secs_f64(),
            dl.as_secs_f64(), mib / dl.as_secs_f64(),
            dm.as_secs_f64() / dl.as_secs_f64()
        );
    }
}
