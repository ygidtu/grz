//! 比对器真实数据验证（手工运行，不进 CI）：
//!
//! ```text
//! cargo test --release --test aligner_real -- --ignored --nocapture
//! ```
//!
//! 验证三件事：
//! 1. 基因组规模索引（mm10，2.6GB）的构建时间与体积；
//! 2. 真实 reads（mouse_rnaseq）的比对率/取向/错配分布/速度；
//! 3. **重建契约**：由 Alignment(contig, pos, rev, mismatches) 按解码规则
//!    还原原始 read，逐字节一致——codec 层将来照此规则实现。

use flate2::read::MultiGzDecoder;
use genozip_rs::aligner::{Alignment, Aligner, RefIndex};
use genozip_rs::reference::Reference;
use std::io::BufRead;
use std::time::Instant;

const MM10: &str = concat!(env!("CARGO_MANIFEST_DIR"), "/../../../../ref/mm10/mm10.fa");
const MOUSE_FQ: &str = concat!(env!("CARGO_MANIFEST_DIR"), "/.bench/mouse_rnaseq_1.fq.gz");

fn base2(b: u8) -> u8 {
    match b {
        b'A' | b'a' => 0,
        b'C' | b'c' => 1,
        b'G' | b'g' => 2,
        _ => 3,
    }
}

/// 按解码规则重建 read（codec 层将照此实现）：
/// exp[i] = rev ? comp(ref[pos + n - 1 - i]) : ref[pos + i]，再按 mismatches 打补丁。
fn reconstruct(al: &Alignment, reference: &Reference, n: usize) -> Vec<u8> {
    let seq = &reference.contigs[al.contig as usize].1;
    let s = al.pos as usize;
    let mut out = vec![0u8; n];
    for i in 0..n {
        out[i] = if al.rev {
            // "TGCA" 即补码表（A→T C→G G→C T→A），按参考碱基 code 索引
            b"TGCA"[base2(seq[s + n - 1 - i]) as usize]
        } else {
            seq[s + i]
        };
    }
    for &(off, rb) in &al.mismatches {
        out[off as usize] = rb;
    }
    out
}

#[test]
#[ignore]
fn mm10_index_and_mouse_rnaseq() {
    // 1) 参考加载
    let t0 = Instant::now();
    let bytes = std::fs::read(MM10).expect("mm10.fa");
    let reference = Reference::from_fasta(&bytes).expect("from_fasta");
    drop(bytes);
    println!(
        "参考加载: {:.1}s, {} contigs",
        t0.elapsed().as_secs_f64(),
        reference.contigs.len()
    );

    // 2) 索引构建
    let t0 = Instant::now();
    let index = RefIndex::build(&reference).expect("index build");
    println!(
        "索引构建: {:.1}s, {} 条（过滤后，{} B/条）",
        t0.elapsed().as_secs_f64(),
        index.len(),
        index.len() * 16 / 1024 / 1024
    );
    let al = Aligner::new(index);

    // 3) 流式读 mouse_rnaseq 前 20k 条的 SEQ 行
    let file = std::fs::File::open(MOUSE_FQ).expect("mouse_rnaseq_1.fq.gz");
    let dec = MultiGzDecoder::new(std::io::BufReader::new(file));
    let mut br = std::io::BufReader::new(dec);
    let max_reads = 20_000;
    let mut reads: Vec<Vec<u8>> = Vec::new();
    let mut line_idx = 0usize;
    loop {
        let mut s = String::new();
        if br.read_line(&mut s).expect("read_line") == 0 {
            break;
        }
        if line_idx % 4 == 1 {
            if reads.len() >= max_reads {
                break;
            }
            reads.push(s.trim_end_matches('\n').as_bytes().to_vec());
        }
        line_idx += 1;
    }
    println!("reads: {}", reads.len());

    // 4) 逐条比对 + 重建验证
    let mut aligned = 0usize;
    let mut rev_cnt = 0usize;
    let mut mm_hist = [0usize; 8]; // 0,1,2,3,4-9,10-19,20-39,40+
    let mut mismatch_total = 0usize;
    let t0 = Instant::now();
    for read in &reads {
        if let Some(a) = al.align(read, &reference) {
            aligned += 1;
            if a.rev {
                rev_cnt += 1;
            }
            let mm = a.mismatches.len();
            mismatch_total += mm;
            mm_hist[match mm {
                0 => 0,
                1 => 1,
                2 => 2,
                3 => 3,
                4..=9 => 4,
                10..=19 => 5,
                20..=39 => 6,
                _ => 7,
            }] += 1;
            // 重建契约：逐字节还原
            let back = reconstruct(&a, &reference, read.len());
            assert_eq!(back, *read, "重建不一致 @pos={} rev={}", a.pos, a.rev);
        }
    }
    let elapsed = t0.elapsed().as_secs_f64();

    println!(
        "比对: {}/{} ({:.1}%), rev {:.1}%, 用时 {:.2}s ({:.1} μs/读, 单线程)",
        aligned,
        reads.len(),
        aligned as f64 / reads.len() as f64 * 100.0,
        rev_cnt as f64 / aligned.max(1) as f64 * 100.0,
        elapsed,
        elapsed / reads.len() as f64 * 1e6
    );
    println!(
        "错配分布 [0,1,2,3,4-9,10-19,20-39,40+]: {:?}, 平均 {:.2}/已比对读",
        mm_hist,
        mismatch_total as f64 / aligned.max(1) as f64
    );

    // 5) 体积估算：已比对读的 SEQ 编码（pos varint + mm 列表）vs 原始字节
    let raw_seq: usize = reads.iter().map(|r| r.len()).sum();
    println!("原始 SEQ 列: {} B（{} reads）", raw_seq, reads.len());
}
