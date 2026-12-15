//! 解压性能分解基准：串行解码 vs 并行解码 vs 并行 gzip（真实 .grz）。
//! 运行：cargo run --release --example decomp_bench -- <file.grz> [threads]
use genozip_rs::container;
use std::fs::File;
use std::io::{sink, Write};
use std::time::Instant;

fn main() {
    let path = std::env::args().nth(1).expect("usage: decomp_bench <file.grz> [threads] [level]");
    let threads: usize = std::env::args().nth(2).map(|s| s.parse().unwrap()).unwrap_or(8);
    let level: u32 = std::env::args().nth(3).map(|s| s.parse().unwrap()).unwrap_or(6);
    let c = std::fs::read(&path).expect("read");
    eprintln!("container = {} MB, threads = {}, level = {}", c.len() >> 20, threads, level);

    // 1) 串行解码 → 丢弃（测纯解码吞吐）
    let t = Instant::now();
    let mut s = sink();
    let st = container::decompress_stream(&c[..], &mut s, None).unwrap();
    let e = t.elapsed();
    eprintln!(
        "serial  plain : {:6.2} s  {:6.1} MiB/s  (out {} MB)",
        e.as_secs_f64(),
        (st.original_size as f64 / 1e6) / e.as_secs_f64(),
        st.original_size >> 20
    );

    // 2) 并行解码 → 丢弃
    let t = Instant::now();
    let mut s = sink();
    let st = container::decompress_parallel(&c[..], &mut s, None, threads, 6, container::OutFlavor::Plain).unwrap();
    let e = t.elapsed();
    eprintln!(
        "par{}   plain : {:6.2} s  {:6.1} MiB/s",
        threads,
        e.as_secs_f64(),
        (st.original_size as f64 / 1e6) / e.as_secs_f64()
    );

    // 3) 并行解码 + 并行 gzip（libdeflate）→ 文件（真实 I/O）
    let t = Instant::now();
    let mut f = File::create("/tmp/opencode/bench_par.gz").unwrap();
    let _ = container::decompress_parallel(&c[..], &mut f, None, threads, level, container::OutFlavor::GzipMember).unwrap();
    f.flush().unwrap();
    let e = t.elapsed();
    eprintln!("par{}   gzip->file : {:6.2} s", threads, e.as_secs_f64());
}
