# genozip-rs（grz）

用 Rust 实现的基因组数据压缩/解压工具与库，支持 **FASTQ、SAM、BAM、VCF**，容器格式 `.grz` 为独立设计。借鉴 Genozip 的列式/VBlock 思想，不复制其源码，不做字节兼容。仅用于学习研究（MIT）。

## 定位与选型（2026-12 评测结论）

| 需求 | 建议 |
|---|---|
| 最小压缩体积、直接生产使用 | **genozip 15.0.11**：BAM 体积比 grz 小 10.0%、orf 小 2.1%、big_mouse 小 4.4%，且功能/格式覆盖更完整 |
| Rust 自主可控、流式低内存、可嵌入 | **grz**：默认档压缩墙钟 7/7 领先、压缩峰值内存除 orf（+1%）外均低于 genozip、多数数据集解压/压缩内存更低；但有下列已知差距 |

本仓库已停止"在现有架构上继续零散调编码模型"的路线；当前定位是**明确边界的独立实现**，不再宣称五维全面超越 genozip。实测（32 线程、默认档、同一台机器、同窗；grz 与 genozip 解压取 3 轮中位数，genozip 压缩为同窗单次）：

| 数据集 | 压缩 wall grz / genozip (s) | 压缩 RSS grz / genozip (MB) | 体积 grz / genozip (B) | 解压 wall grz / genozip (s) | 解压 RSS grz / genozip (MB) |
|---|---:|---:|---:|---:|---:|
| atac_nextseq (FASTQ 36.6MB) | 1.20 / 2.45 | 269 / 277 | 1,739,719 / 2,067,309 | 0.63 / 0.49 | 188 / 186 |
| mouse_rnaseq (FASTQ 66.4MB) | 1.36 / 2.43 | 362 / 480 | 8,353,545 / 8,556,364 | 0.76 / 0.71 | 221 / 281 |
| wgs_aviti (FASTQ 106.4MB) | 2.08 / 2.57 | 562 / 731 | 7,088,089 / 7,190,111 | 0.85 / 0.94 | 358 / 396 |
| orf (FASTQ 134.4MB) | 1.80 / 2.57 | 702 / 694 | 6,009,703 / 5,886,145 | 0.71 / 1.09 | 440 / 534 |
| rep.bam (BAM 17MB) | 3.68 / 4.28 | 1,087 / 2,747 | 6,503,580 / 5,911,623 | 1.24 / 2.10 | 780 / 1,618 |
| vcf_1m (VCF 60.5MB) | 1.77 / 2.42 | 415 / 750 | 315,844 / 344,805 | 0.44 / 0.79 | 211 / 203 |
| big_mouse (FASTQ 531MB) | 4.27 / 4.93 | 1,398 / 1,424 | 66,831,130 / 64,036,292 | 3.11 / 2.37 | 1,372 / 1,578 |

- 数据为一次同窗多轮实测（不同负载下绝对耗时/内存会漂移，相对关系稳定）；genozip 输出对线程数敏感且跨运行有约 1% 体积波动。
- **已知差距（不隐瞒）**：解压 wall 在 atac（+29%）、mouse（+7%）、big_mouse（+31%）仍慢于 genozip；解压 CPU 在 FASTQ 与 BAM 多数高于 genozip（QUAL/SEQ 用 libbsc/brotli 解码，BAM 用 libdeflate level 6 重压，而 genozip 用专用模型与 igzip）；体积在 BAM、orf、big_mouse 仍偏大。根因在编码模型/底层编解码器差异，非单点工程参数可消除。

## 本版工程收尾（不改编码模型、不改 `.grz` 输出字节）

- **压缩/解压有界流式窗口**：压缩窗口 8、解压在途上限 16，读/编码(解码)/写出重叠，不再整文件攒批。`big_mouse` 压缩 wall 6.58→4.27s、峰值 RSS 2,563→1,398MB、CPU 79.5→24.0s（32t）；其余 6 数据集压缩墙钟 -10.5%~+2.8%、RSS 持平或下降（atac 小文件 +7% 来自线程局部工作区）。
- **解压输出 gzip 小成员并行**：成员由「每 VBlock 一个（16MB）」改为每 1MiB 一个（multi-member gzip，合法），成员压缩 rayon 并行；默认 level 保持 6（5 个 FASTQ 还原体积仍为 genozip 的 92–97%，全部更小）。
- **写出流水线**：明文 md5（顺序摘要）与写盘+文件 xxh3 拆到两级专用线程，与解码重叠；压缩侧流式 XXH3 去掉整块副本；线程局部复用 libdeflate Compressor。
- **BAM BGZF**：64KiB 成员 deflate 并行；解压命令将 rayon 池线程数对齐 `--threads`。
- 结果：7 数据集 `.grz` 与改动前**逐字节相同**，无损 roundtrip / `verify` / 内容 md5 全通过；`cargo test --release` **181 passed / 0 failed**。解压墙钟较上一版全部下降约 10–30%（本机不同负载下 7 数据集均为正收益）。

## 构建与测试

```bash
cargo build --release          # 产物 target/release/grz
cargo test --release           # 181 passed / 1 ignored
cargo clippy --release
```

含 C 加速后端（libdeflate、zstd 自带 C 源码、vendored libbsc），构建需 C/C++ 工具链（`cc`、`g++`）。

## 跨平台构建（实测验证过的方法）

> 2026-12-22 修正：早期（0.1.0 时代，项目只有 C 依赖）`musl-gcc` 静态构建可用；引入 vendored libbsc（**C++**，2026-12-10）后该路线失效——静态 musl 链接需要 `libstdc++.a`，musl-gcc 只能借用宿主 glibc 的 libstdc++（本机缺失且 ABI 不兼容），报 `cannot find -lstdc++`。此前 README 的 musl 说明为过时声明，以本节为准。

**Linux x86_64（glibc 动态）**
```bash
cargo build --release          # 产物 target/release/grz
```

**Linux 静态 musl（x86_64 / aarch64，实测可行）**——需 zig 提供静态 libc++（libbsc 是 C++）：
```bash
# 一次性环境准备
rustup target add x86_64-unknown-linux-musl aarch64-unknown-linux-musl
python3 -m pip install --user ziglang          # zig 以 python 模块分发
cargo install cargo-zigbuild                   # 或从 rust-cross/cargo-zigbuild releases 装预编译

# 构建（zigbuild 经环境变量覆盖 linker，不依赖 .cargo/config.toml）
cargo zigbuild --release --target x86_64-unknown-linux-musl    # 或 aarch64-unknown-linux-musl
# 产物 target/<target>/release/grz：静态链接、无运行时依赖（file: "statically linked"）
```

实测记录（0.3.0，2026-12-22）：x86_64 musl 产物在本机跑通 compress/decompress、内容 md5 无损；与 glibc 构建产出的 `.grz` **逐字节一致**；解压 glibc 版产物正常。aarch64 musl 已产出静态二进制并通过 `file` 校验，**未做运行验证**（本机无 qemu-user）。

**macOS / Windows**：Rust target 可安装，但**本仓库从未实际验证过**这两个平台的构建与运行，不在此承诺。

## 使用

```bash
grz compress <in> [-o out] [-f] [--format fastq|sam|bam|vcf]
              [--vblock-mb F] [--level N] [--threads T] [-r ref.fa | -R ref.fa]
grz decompress <in.grz> [-o out] [-f] [--keep-name] [-r ref.fa]
              [-p|--plain-text] [--threads T] [--level L]   # 默认输出 gzip；-p 纯文本；BAM 恒为 BGZF
grz verify <in.grz> [-r ref.fa]
grz info <in.grz>
```

- **输入**：`.fastq/.fq(.gz)`、`.sam`、`.bam`（BGZF）、`.vcf(.gz)`；`-` 表示 stdin/stdout。
- **无损口径**：FASTQ/SAM/VCF 文本字节级往返；BAM 原始 BAM 字节级一致（输出 BGZF 块边界可与原文件不同，与 Genozip 同类）。解压自动比对 `<input>.md5` 内容 md5（不符退出码 2）。
- **md5 分发清单**：压缩默认生成 `<输出>.md5`（GNU md5sum 格式，固定记录 `.grz` 与解压明文内容 md5，接收方 `md5sum -c` 可验）。
- **参考差分**：BAM 默认走数据自建参考（self-ref，无外部参考）；`-r ref.fa` 走外部参考 ART 差分（FASTQ 内置 minimizer 比对器存位置+错配）；`-R ref.fa` 将参考 zstd 压缩后内嵌进 `.grz`（解压无需 `-r`，容器增大）。参考以 `xxh3` 摘要绑定，错/缺参考报错退出码 2。
- **`--keep-original-gz` / `-k`**：把原始 `.gz` 字节整体入容器（`FORMAT_RAW`），解压字节级还原、文件级 md5 不变；代价是体积接近 `1.0x`（实测约 +131% vs 列式）。genozip 对普通 `.gz` 不保证文件级 md5 同一。
- **退出码**：0 成功；1 输出已存在/参数类失败；2 容器损坏/校验失败/缺参考；3 输入不可读；64 参数错误。

## 容器与模块

`.grz`：文件头 → VBlock 序列（每块多 Section：codec 变换 × 通用压缩器 + crc32/xxh3）→ Footer（VBlock 索引、原始大小、记录数、文件 xxh3、原文件名）。压缩/解压流式、`--threads` 控制并行。

| 模块 | 职责 |
|---|---|
| `src/container.rs` | 容器布局、流式压缩/解压、有界窗口、并行写出流水线、校验 |
| `src/parse/{fastq,sam,bam,vcf}.rs` | 格式解析/列式转置/还原、BGZF、参考差分 |
| `src/compress.rs` / `src/coder.rs` | 通用压缩器（stored/flate/brotli/lz4/zstd/lzma/bzip2/bsc）与字段变换（raw/delta/acgt2bit） |
| `src/pbwt.rs`、`src/reference.rs`、`src/aligner.rs` | VCF PBWT 编码、参考索引与 FASTQ minimizer 比对 |
| `src/gzreader.rs` | libdeflate 多成员 gzip 流式读取 + 预取管线 |
| `src/main.rs` | CLI（compress/decompress/verify/info）、进度、退出码 |

## 已知限制

- 体积/解压 CPU 在部分数据集仍落后 genozip（见上表）；未做 genozip 的 `--deep/--bamass` 联合压缩。
- 解压输出多成员 gzip 的 gzip 字节流不等于原 `.gz`（内容字节一致；文件级 md5 需 `--keep-original-gz`）。
- 参考差分要求解压端持有同一参考（或压缩时 `-R` 内嵌）；FASTQ minimizer 比对不支持 indel/剪接（回退字面存储，无损）。
- PBWT 跨站点有依赖，编码排序以串行为主。
- 不实现任何许可证/网络/激活校验；`genozip` 二进制属 Genozip Limited 商业许可，与本项目无关。

## 许可证

本项目 MIT。vendored `bsc/` 为 libbsc 3.3.12（Apache-2.0）。详见 `LICENSE`、`bsc/README.md`；容器格式细节见 `docs/FORMAT.md`，历史评测记录见 `docs/EVALUATION.md`。
