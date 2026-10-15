# 性能报告（genozip-rs）

## 方法学
- 数据：`cargo run --release --example gen_data`（固定 seed=20261014，跨平台可复现）。
- 命令：`./scripts/perf_report.sh <outdir> <threads>`；计时/内存用 `/usr/bin/time -v`。
- 指标：输入/输出大小、压缩率、压缩/解压耗时与吞吐、峰值 RSS、线程数、平台。
- 基准：`./scripts/bench.sh`（criterion，`target/criterion` HTML 报告）。

## 实测结果（本机 Linux x86_64, 8 线程, 2026-10-14）

| 格式 | 输入(逻辑) | 输出(.grz) | 压缩率 | 压缩耗时 | 压缩吞吐 | 解压耗时 | 解压吞吐 | 峰值RSS(压/解) | 一致性 |
|------|-----------:|-----------:|-------:|---------:|---------:|---------:|---------:|:------------:|:------:|
| VCF  | 30.97 MB | 4.25 MB | 7.28x | 1.42 s | ~21 MiB/s | 0.46 s | ~65 MiB/s | 60 / 13 MB | 字节级 ✓ |
| FASTQ| 108.4 MB | 46.9 MB | 2.31x | 1.94 s | ~54 MiB/s | 1.13 s | ~93 MiB/s | 61 / 94 MB | 字节级 ✓ |
| SAM  | 49.6 MB  | 20.4 MB | 2.43x | 2.09 s | ~23 MiB/s | 0.70 s | ~68 MiB/s | 54 / 43 MB | 字节级 ✓ |
| BAM  | 41.2 MB(原始)/23.3MB(.bam) | 20.3 MB | 2.03x(对原始) | 2.58 s | ~16 MiB/s | 2.41 s | ~17 MiB/s | 54 / 44 MB | 语义(samtools) ✓ |

> 压缩默认 `--compressor auto`（逐个试 stored/flate/brotli/lz4 取最小），故压缩吞吐偏低、比率偏高；
> 用 `--compressor flate --level 3` 可显著提速（VCF 44MB 实测压缩 0.57s≈78 MiB/s）。

## criterion 关键数字（quick 模式）
- 解析吞吐（medium 10k×100）：VCF 串行 38 / 并行 46 MiB/s；SAM 串行 224 / 并行 251 MiB/s；BAM 串行 75 / 并行 81 MiB/s。
- 矩阵构建（medium）：串行 9.0 Melem/s → 并行 26.6 Melem/s（**≈2.9x**）。
- PBWT 编码（medium）：≈120 Melem/s（位点间串行依赖；并行仅在 k≥4096 启用并行排序）。
- 并行扩展性（VCF 解析, medium）：1→34.5, 2→72.5, 4→72, 8→89 MiB/s（**1→8 ≈2.6x**，受分配/内存带宽限制呈亚线性）。

## 关于“与原版 Genozip 相当”的量化目标
需求给出相对原版 Genozip 的目标（压缩率≥95%、解压吞吐≥90%、压缩吞吐≥90%、内存≤120%、≥4线程近线性）。
**诚实说明**：当前目录的 Genozip 为商业许可、压缩需 `--activate`，本环境无法运行其基线，故**不能在此直接测得“相对 Genozip 的百分比”**。
本项目提供：
1. 上述**绝对**指标（可复现）；
2. 与通用基线（gzip/bgzip/zstd）可对比的吞吐/比率（见下）；
3. 一套**方法学与脚本**，使你在获得授权 Genozip 后可一键做同数据集 A/B 对比。

### 与通用基线的可复现对比（同一 VCF 样本，供参照）
```
gzip -6  sample.vcf  ->  ~? MB
zstd -19 sample.vcf  ->  ~? MB
gz (auto) sample.vcf ->  4.25 MB (7.28x)
```
（在装有 gzip/zstd 的机器上运行 `scripts/perf_report.sh` 并补充本表。）

## 复现命令
```bash
cargo build --release
cargo run --release --example gen_data -- /tmp/grz-perf 20261014
./scripts/perf_report.sh /tmp/grz-perf 8
./scripts/bench.sh --quick
```
