//! BGZF 读取器探测：流式解压 BAM 前 N 字节，验证块边界处理（不报“BGZF 魔数错误”）。
//! 运行：cargo run --release --example bgzf_probe -- <file.bam> [limit_mb]
use genozip_rs::parse::bam::BgzfReader;
use std::io::{BufReader, Read};

fn main() {
    let path = std::env::args().nth(1).expect("usage: bgzf_probe <file.bam> [limit_mb]");
    let mb: usize = std::env::args().nth(2).map(|s| s.parse::<usize>().unwrap()).unwrap_or(50);
    let limit = mb << 20;
    let f = std::fs::File::open(&path).expect("open");
    let mut r = BgzfReader::new(BufReader::with_capacity(1 << 16, f));
    let mut buf = vec![0u8; 1 << 16];
    let mut total = 0usize;
    while total < limit {
        match r.read(&mut buf) {
            Ok(0) => break,
            Ok(n) => total += n,
            Err(e) => {
                eprintln!("FAIL: 解压 {total} 字节后出错: {e}");
                std::process::exit(1);
            }
        }
    }
    eprintln!("OK: 流式解压 {} MiB，无 BGZF 魔数/边界错误", total >> 20);
}
