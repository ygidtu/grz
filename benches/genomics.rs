//! criterion 性能基准：解析 / 矩阵构建 / PBWT，串行 vs 并行，三档规模 + 线程扩展性。
//!
//! 运行：`cargo bench`（生成 HTML 报告于 target/criterion）。
use criterion::{black_box, criterion_group, criterion_main, BenchmarkId, Criterion, Throughput};
use genozip_rs::parse::bam::{self, Bam};
use genozip_rs::parse::sam::{self, Sam};
use genozip_rs::parse::vcf::{self, Vcf};
use genozip_rs::pbwt::{self, MissingPolicy};
use genozip_rs::synth;
use rayon::ThreadPool;

/// 三档规模：(variants/records, samples)
const SCALES: [(&str, usize, usize); 3] = [
    ("small_100x10", 100, 10),
    ("medium_10k_x100", 10_000, 100),
    ("large_100k_x1k", 100_000, 1_000),
];

fn pool(n: usize) -> ThreadPool {
    rayon::ThreadPoolBuilder::new().num_threads(n).build().unwrap()
}

fn bench_parsers(c: &mut Criterion) {
    let mut g = c.benchmark_group("parse_vcf");
    for (name, m, n) in SCALES {
        let raw = synth::synth_vcf(m, n, 1);
        g.throughput(Throughput::Bytes(raw.len() as u64));
        g.bench_function(BenchmarkId::new("serial", name), |b| {
            b.iter(|| vcf::parse_vcf(black_box(&raw)).unwrap())
        });
        g.bench_function(BenchmarkId::new("parallel", name), |b| {
            b.iter(|| vcf::parse_vcf_parallel(black_box(&raw), 1 << 20).unwrap())
        });
    }
    g.finish();

    let mut g = c.benchmark_group("parse_sam");
    for (name, m, _n) in SCALES {
        let raw = synth::synth_sam(m, 100, 2);
        g.throughput(Throughput::Bytes(raw.len() as u64));
        g.bench_function(BenchmarkId::new("serial", name), |b| {
            b.iter(|| sam::parse_sam(black_box(&raw)).unwrap())
        });
        g.bench_function(BenchmarkId::new("parallel", name), |b| {
            b.iter(|| sam::parse_sam_parallel(black_box(&raw), 1 << 20).unwrap())
        });
    }
    g.finish();

    let mut g = c.benchmark_group("parse_bam");
    for (name, m, _n) in SCALES {
        let raw = synth::synth_bam(m, 100, 3);
        g.throughput(Throughput::Bytes(raw.len() as u64));
        g.bench_function(BenchmarkId::new("serial", name), |b| {
            b.iter(|| bam::parse_bam(black_box(&raw)).unwrap())
        });
        g.bench_function(BenchmarkId::new("parallel", name), |b| {
            b.iter(|| bam::parse_bam_parallel(black_box(&raw), 1 << 20).unwrap())
        });
    }
    g.finish();
}

fn bench_pbwt(c: &mut Criterion) {
    let mut g = c.benchmark_group("genotype_matrix");
    for (name, m, n) in SCALES {
        let raw = synth::synth_vcf(m, n, 1);
        let v = vcf::parse_vcf(&raw).unwrap();
        g.throughput(Throughput::Elements((m * n) as u64));
        g.bench_function(BenchmarkId::new("build_serial", name), |b| {
            b.iter(|| pbwt::build_genotype_matrix(black_box(&v), MissingPolicy::Fill(0)).unwrap())
        });
        g.bench_function(BenchmarkId::new("build_parallel", name), |b| {
            b.iter(|| {
                pbwt::build_genotype_matrix_parallel(black_box(&v), MissingPolicy::Fill(0)).unwrap()
            })
        });
    }
    g.finish();

    let mut g = c.benchmark_group("pbwt_encode");
    for (name, m, n) in SCALES {
        let raw = synth::synth_vcf(m, n, 1);
        let v = vcf::parse_vcf(&raw).unwrap();
        let mat = pbwt::build_genotype_matrix(&v, MissingPolicy::Fill(0)).unwrap();
        g.throughput(Throughput::Elements((m * n * 2) as u64));
        g.bench_function(BenchmarkId::new("serial", name), |b| {
            b.iter(|| pbwt::encode_pbwt(black_box(&mat)))
        });
        g.bench_function(BenchmarkId::new("parallel", name), |b| {
            b.iter(|| pbwt::encode_pbwt_parallel(black_box(&mat)))
        });
    }
    g.finish();
}

/// 并行扩展性：固定 medium 规模，比较 1/2/4/8 线程的并行解析耗时。
fn bench_scaling(c: &mut Criterion) {
    let (m, n) = (10_000, 100);
    let raw = synth::synth_vcf(m, n, 1);
    let mut g = c.benchmark_group("vcf_parallel_scaling");
    g.throughput(Throughput::Bytes(raw.len() as u64));
    for t in [1usize, 2, 4, 8] {
        let p = pool(t);
        g.bench_function(BenchmarkId::new("threads", t), |b| {
            b.iter(|| p.install(|| vcf::parse_vcf_parallel(black_box(&raw), 1 << 18).unwrap()))
        });
    }
    g.finish();
}

/// 容器压缩吞吐（流式 + 并行），作为端到端参考。
fn bench_container(c: &mut Criterion) {
    use genozip_rs::compress::Strategy;
    use genozip_rs::container::{self, CompressOptions};
    let mut g = c.benchmark_group("container_compress");
    for (name, m, n) in SCALES {
        let raw = synth::synth_vcf(m, n, 1);
        g.throughput(Throughput::Bytes(raw.len() as u64));
        let opts = CompressOptions {
            vblock_bytes: 1 << 20,
            strategy: Strategy::Fixed(genozip_rs::compress::Compressor::Flate),
            level: 3,
            threads: 0,
            checksum: true,
            reference: None,
            embed_reference: false,
            fast: false,
        };
        g.bench_function(BenchmarkId::new("vcf_flate", name), |b| {
            b.iter(|| container::compress(black_box(&raw), &Vcf, &opts).unwrap())
        });
    }
    g.finish();
    let _ = (Sam, Bam);
}

criterion_group!(benches, bench_parsers, bench_pbwt, bench_scaling, bench_container);
criterion_main!(benches);
