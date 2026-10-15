//! 可复现测试数据生成器：`cargo run --release --example gen_data -- <outdir> [seed]`
//!
//! 在 <outdir> 下生成 perf 规模的 VCF / SAM / BAM / FASTQ 样本（固定 seed，跨平台一致）。
use genozip_rs::synth;
use std::path::Path;

fn main() {
    let out = std::env::args().nth(1).unwrap_or_else(|| "testdata".to_string());
    let seed: u64 = std::env::args().nth(2).and_then(|s| s.parse().ok()).unwrap_or(20261014);
    std::fs::create_dir_all(&out).expect("create outdir");
    let dir = Path::new(&out);

    // 规模可按需调整；这里给“中等偏大”的可复现样本。
    let vcf = synth::synth_vcf(200_000, 30, seed);
    std::fs::write(dir.join("sample.vcf"), &vcf).unwrap();
    let fq = synth::synth_fastq(500_000, 100, seed + 1);
    std::fs::write(dir.join("sample.fq"), &fq).unwrap();
    let sam = synth::synth_sam(200_000, 100, seed + 2);
    std::fs::write(dir.join("sample.sam"), &sam).unwrap();
    let bam = synth::synth_bam(200_000, 100, seed + 3);
    std::fs::write(dir.join("sample.bam"), &bam).unwrap();

    println!(
        "已生成: sample.vcf({}B) sample.fq({}B) sample.sam({}B) sample.bam({}B) seed={seed}",
        vcf.len(),
        fq.len(),
        sam.len(),
        bam.len()
    );
}
