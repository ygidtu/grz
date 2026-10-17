# Changelog

本项目所有值得注意的变更都会记录在此文件。
格式遵循 [Keep a Changelog](https://keepachangelog.com/zh-CN/1.1.0/)，版本号遵循 [语义化版本](https://semver.org/lang/zh-CN/)。

## [Unreleased]

### Added
- `--embed-reference`：ART 压缩时可选把参考 FASTA（zstd 压缩后）内嵌进 `.grz`，解压无需外部 `--reference`（自包含，便于分发）；`FORMAT_VERSION` 升到 3，reader 兼容 v2。
- 可选 IO 进度条（`-v` 启用）：按输入文件总大小在 stderr 显示单行进度条（已处理/总字节、百分比、速率、ETA），宽度自适应终端，刷新 ≤10 次/秒；输入 <1MB、stderr 非 TTY 或总大小未知（stdin）时自动降级为仅输出最终统计。默认模式输出不变。

## [0.1.0]

### Added
- 自研 `.grz` 容器格式（HEADER / VBlock / Section 列式转置 / Footer 索引，三级校验：section CRC32、VBlock xxh3、文件 xxh3）。
- 四种格式支持：FASTQ、SAM、BAM（BGZF，原始字节级往返）、VCF。
- 字段级可逆编码：`raw` / `delta` / `acgt2bit` / `fqz`（质量码本）。
- 通用压缩后端：`stored` / `flate` / `brotli` / `lz4` / `zstd`，`auto` 择优。
- PBWT 式基因型编码（VCF），rayon 并行分块与并行解析，流式 I/O。
- 参考差分（ART）+ gpos：BAM 与 SAM 的 SEQ 相对参考编码，参考以 xxh3 摘要绑定。
- paired-end FASTQ（R1+R2）单容器打包（外层 `GRNZP` 容器，内含两个子 `.grz`）。
- 并行解压 `decompress_parallel`：并行解码 VBlock + 并行 gzip（multi-member 输出）。
- 流式解压与流式 paired 压缩（去全量载入，峰值内存 ≈ `threads×vblock`）。
- 解压输出 gzip 后端切换为 libdeflate；deflate 压缩后端切换为 libdeflate。
- 新增 `libdeflater`、`zstd` 依赖（C 加速后端，静态嵌入）。
- CLI 子命令：`compress` / `decompress` / `verify` / `info`；`--paired`、`--threads`、`--level`、`--reference`、`-p/--plain-text`。
- 仓库规范：README、CONTRIBUTING、CHANGELOG、LICENSE（MIT）、rustfmt.toml、clippy.toml、`.cargo/config.toml`（musl 目标）。

### Performance
- 解压（真实 808 MB FASTQ 容器 / 明文 6.6 GB / 8 线程）：串行 miniz 517 s → 并行 miniz 173 s → 并行 libdeflate 60 s（约 8.6×）。
- 纯解码吞吐 152 → 433 MiB/s。
- 解压输出 gzip 吞吐：zstd 562 MiB/s、libdeflate 显著快于 miniz_oxide。

### Fixed
- BGZF 读取器在块边界（`window` 残留 1–11 字节）误报“BGZF 魔数错误”，改为“需要更多输入”。
