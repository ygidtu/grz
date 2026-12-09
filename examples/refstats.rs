//! 参考差分模式的小样本理论验证工具（P1c 量化用）。
//!
//! 用法：`cargo run --release --example refstats -- <fastq[.gz]> <ref.fa> [N=20000]`
//!
//! 对齐前 N 条读，按 encode_seq_ref 的真实布局计算每条 blob 字节（未压缩口径），
//! 输出：
//! - 对齐类型构成（单段/split/literal）：条数占比 + SEQ 列字节占比
//! - 单段/split 对齐的错配数分布（判断"错配编码效率"优化的理论上限）
//! - literal 读画像：长度、含 N、低质量特征——判断"提高比对覆盖率"的空间
//!
//! 口径：blob 字节 = 列打包前的记录级长度；对最终压缩产物的影响还需乘 SEQ 列
//! 压缩系数（各类型不同），本工具给的是编码前上界口径。

use flate2::read::MultiGzDecoder;
use genozip_rs::aligner::{Aligner, RefIndex};
use genozip_rs::parse::fastq::Fastq;
use genozip_rs::reference::Reference;
use genozip_rs::varint;
use std::fs::File;
use std::io::Read;

/// 与 encode_seq_ref 相同的 blob 布局，返回字节数与错配数
fn blob_stats(
    seq: &[u8],
    a: Option<genozip_rs::aligner::Alignment>,
) -> (usize, Option<(usize, usize)>) {
    // 返回 (blob 字节, Some((类型, 错配数)))；类型 0=literal 1=单段 2=split
    match a {
        None => (1 + seq.len(), Some((0, 0))),
        Some(al) => {
            let mut out = Vec::with_capacity(16);
            let (tag, l1) = if al.split.is_none() {
                (1u8, None)
            } else {
                (2u8, al.split.map(|(l, _)| l as usize))
            };
            out.push(tag);
            varint::write_varint(&mut out, al.contig as u64);
            varint::write_varint(&mut out, al.pos);
            if tag == 1 {
                out.push(al.rev as u8);
            } else if let Some(l1) = l1 {
                let intron = al.split.unwrap().1;
                varint::write_varint(&mut out, l1 as u64);
                varint::write_varint(&mut out, intron);
            }
            varint::write_varint(&mut out, al.mismatches.len() as u64);
            for &(off, b) in &al.mismatches {
                varint::write_varint(&mut out, off as u64);
                out.push(b);
            }
            (out.len(), Some((tag as usize, al.mismatches.len())))
        }
    }
}

fn main() {
    let fq_path = std::env::args().nth(1).expect("用法: refstats <fastq[.gz]> <ref.fa> [N]");
    let ref_path = std::env::args().nth(2).expect("缺参考路径");
    let n_limit: usize = std::env::args()
        .nth(3)
        .and_then(|s| s.parse().ok())
        .unwrap_or(20_000);

    // 读 FASTQ（gz 自动解压）
    let raw = if fq_path.ends_with(".gz") {
        let mut buf = Vec::new();
        MultiGzDecoder::new(File::open(&fq_path).unwrap())
            .read_to_end(&mut buf)
            .unwrap();
        buf
    } else {
        std::fs::read(&fq_path).unwrap()
    };
    let records = Fastq::parse_records(&raw).unwrap();
    let n = records.len().min(n_limit);
    eprintln!("读入 {} 条，分析前 {} 条；加载参考 …", records.len(), n);

    let ref_bytes = std::fs::read(&ref_path).unwrap();
    let reference = std::sync::Arc::new(Reference::from_fasta(&ref_bytes).unwrap());
    drop(ref_bytes);
    let (index, from_cache) = RefIndex::build_cached(&reference).unwrap();
    eprintln!("索引 {} 条（{}）", index.len(), if from_cache { "缓存命中" } else { "新建" });
    let aligner = Aligner::new(index);

    let mut n_ref = 0usize;
    let mut n_split = 0usize;
    let mut n_lit = 0usize;
    let mut bytes_ref = 0usize;
    let mut bytes_split = 0usize;
    let mut bytes_lit = 0usize;
    let mut mm_hist = [0usize; 7]; // 0,1,2,3-5,6-10,11-20,>20
    let mut lit_with_n = 0usize;
    let mut lit_len_sum = 0usize;
    // literal 读锚点诊断：零命中 vs 有命中但被拒（决定 rescue 策略）
    let mut lit_zero_hit = 0usize;
    let mut lit_few_hit = 0usize; // 1-5 个命中
    let mut lit_many_hit = 0usize; // ≥6 个命中（有锚点但簇/错配门槛拒绝）

    for rec in &records[..n] {
        let a = aligner.align(&rec.seq, &reference);
        let (bl, kind) = blob_stats(&rec.seq, a);
        match kind.unwrap().0 {
            0 => {
                n_lit += 1;
                bytes_lit += bl;
                lit_len_sum += rec.seq.len();
                if rec.seq.contains(&b'N') || rec.seq.contains(&b'n') {
                    lit_with_n += 1;
                }
                // 锚点诊断：种子命中数（原始命中，不做越界过滤）
                let nh: usize = Aligner::seeds(&rec.seq)
                    .iter()
                    .map(|(key, _, _)| aligner.index.lookup(*key).len())
                    .sum();
                match nh {
                    0 => lit_zero_hit += 1,
                    1..=5 => lit_few_hit += 1,
                    _ => lit_many_hit += 1,
                }
            }
            1 => {
                n_ref += 1;
                bytes_ref += bl;
            }
            _ => {
                n_split += 1;
                bytes_split += bl;
            }
        }
        if let Some((_, mm)) = kind {
            let bucket = match mm {
                0 => 0,
                1 => 1,
                2 => 2,
                3..=5 => 3,
                6..=10 => 4,
                11..=20 => 5,
                _ => 6,
            };
            mm_hist[bucket] += 1;
        }
    }

    let total_bytes = bytes_ref + bytes_split + bytes_lit;
    let pct = |x: usize| x * 100 / total_bytes.max(1);
    println!("== refstats: {fq_path} × {ref_path}（前 {n} 条）==\n");
    println!(
        "类型      条数    条数占比   blob字节     字节占比   平均B/条"
    );
    let row = |name: &str, cnt: usize, bytes: usize| {
        println!(
            "{name:<8} {cnt:>7}  {:>6.2}%  {:>10}  {:>6.1}%   {:>6.1}",
            cnt * 100 / n,
            bytes,
            pct(bytes),
            bytes as f64 / cnt.max(1) as f64
        );
    };
    row("单段", n_ref, bytes_ref);
    row("split", n_split, bytes_split);
    row("literal", n_lit, bytes_lit);
    println!(
        "合计      {n:>7}   100.00%  {total_bytes:>10}              {:>5.1}",
        total_bytes as f64 / n as f64
    );
    println!("\n错配数分布（单段+split）:");
    let labels = ["0", "1", "2", "3-5", "6-10", "11-20", ">20"];
    for (l, c) in labels.iter().zip(&mm_hist) {
        println!("  mm={l:<5} {c:>7}");
    }
    let aligned = n_ref + n_split;
    println!(
        "\nliteral 画像: 含N {}%  平均长 {:.0}bp",
        lit_with_n * 100 / n_lit.max(1),
        lit_len_sum as f64 / n_lit.max(1) as f64
    );
    println!(
        "literal 锚点诊断: 零命中 {}%  少量命中(1-5) {}%  多命中(≥6,被簇/门槛拒) {}%",
        lit_zero_hit * 100 / n_lit.max(1),
        lit_few_hit * 100 / n_lit.max(1),
        lit_many_hit * 100 / n_lit.max(1),
    );
    println!("比对率（含split）: {:.1}%", aligned * 100 / n);
}