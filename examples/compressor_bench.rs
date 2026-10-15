//! 压缩器对比基准：各 Compressor 在真实数据上的压缩率与压缩/解压吞吐。
//! 运行：cargo run --release --example compressor_bench -- <file> [level]
use genozip_rs::compress::Compressor;
use std::time::Instant;

fn main() {
    let path = std::env::args().nth(1).expect("usage: compressor_bench <file> [level]");
    let level: u32 = std::env::args().nth(2).map(|s| s.parse().unwrap()).unwrap_or(6);
    let data = std::fs::read(&path).unwrap();
    eprintln!("data = {} MB, level = {}", data.len() >> 20, level);
    for c in [Compressor::Flate, Compressor::Brotli, Compressor::Lz4, Compressor::Zstd] {
        let t = Instant::now();
        let enc = c.encode(&data, level).unwrap();
        let ct = t.elapsed();
        let t = Instant::now();
        let dec = c.decode(&enc).unwrap();
        let dt = t.elapsed();
        assert_eq!(dec, data, "{c:?} roundtrip");
        let mib = data.len() as f64 / 1e6;
        eprintln!(
            "{:?} comp {:5.2}s ({:6.1} MiB/s) -> {:>10} B ({:5.2}x) | decomp {:5.2}s ({:6.1} MiB/s)",
            c,
            ct.as_secs_f64(),
            mib / ct.as_secs_f64(),
            enc.len(),
            mib / (enc.len() as f64 / 1e6),
            dt.as_secs_f64(),
            mib / dt.as_secs_f64(),
        );
    }
}
