# genozip-rs（教学/研究用基因组压缩器）

用 Rust 实现、可独立运行的基因组数据压缩/解压工具，同时提供库接口。**同时正式支持 VCF、BAM、SAM、FASTQ 四种格式**（无优先级之分）。

借鉴 [Genozip](https://genozip.com) 论文与 CLI 的**核心思想**：
> 文件 → VBlock 分块 → 每字段一个 Section（列式转置）→ 字段级专用 coder（可逆变换）→ 通用块压缩 → 分块摘要校验 → Footer 索引；
> 并实现 **PBWT 式基因型编码**、**rayon 并行分块**、**流式 I/O**、**criterion 基准**。

## 许可与差异声明（重要）
- 当前目录的 `genozip` 二进制是 **Genozip Limited 商业许可**（"Patent pending"，需激活）。本项目**不复制其源码、不做字节兼容、不实现任何激活/许可证/网络校验**。
- 容器格式 `.grz` 为**原创**（见 [`docs/FORMAT.md`](docs/FORMAT.md)），与 Genozip **不二进制兼容**；对文本格式保证**字节级**往返，对 BAM 保证**语义级**往返（关键字段一致，BGZF 块边界可不同）。
- **vendored 第三方依赖**：[`bsc/`](bsc/README.md) 是 [libbsc](http://libbsc.com/)（**Apache-2.0**，Ilya Grebnov，v3.3.12）的原样拷贝，用于 QUAL/TAGS 段的上下文混合压缩（`Compressor::Bsc`）；与本项目 MIT 许可兼容，详见 [`bsc/README.md`](bsc/README.md)。
- 仅用于学习研究。

## 支持格式与输入
| 格式 | 输入扩展名 | 往返保证 |
|------|-----------|----------|
| FASTQ | `.fastq` `.fq` `.fastq.gz` `.fq.gz` | 字节级 |
| SAM | `.sam` | 字节级 |
| BAM | `.bam`（BGZF） | **原始 BAM 字节级**（`bgzip -d` 逐字节一致；输出为合法 BGZF，块边界可能与原文件不同） |
| VCF | `.vcf` `.vcf.gz` | 字节级 |

## 安装与构建
```bash
cargo build --release          # 生成 target/release/grz
cargo test                     # 单元 + 集成 + 属性测试
cargo bench --bench genomics   # criterion 基准（--quick 更快）
```
跨平台：Linux x86_64 / macOS arm64 / Windows x86_64。压缩后端含纯 Rust（brotli/lz4/flate2）与 C 加速（**libdeflate** 加速 deflate、**zstd** 内含 FSE/HUF 熵编码）；后者需 C 工具链（`cc`/`gcc`）。

## 跨平台编译

因含 C 加速后端（libdeflate、zstd 自带 C 源码，经 `cc` 编译并**静态嵌入**二进制），跨平台需目标平台的 C 工具链。

### 本机原生构建
```bash
cargo build --release                 # 当前平台，产物 target/release/grz
```

### 指定 Rust target
```bash
# Linux x86_64（glibc）
cargo build --release --target x86_64-unknown-linux-gnu

# Linux x86_64（musl，静态链接、无 glibc 依赖，最通用）
rustup target add x86_64-unknown-linux-musl
sudo dnf install musl-tools           # Fedora/RHEL；Debian/Ubuntu: sudo apt install musl-tools
cargo build --release --target x86_64-unknown-linux-musl
# 产物 target/x86_64-unknown-linux-musl/release/grz（ldd: statically linked）

# macOS（Apple Silicon；需在 macOS 上构建，或用 osxcross）
cargo build --release --target aarch64-apple-darwin

# Windows（需 MSVC 生成工具，或 cargo-xwin 交叉）
cargo build --release --target x86_64-pc-windows-msvc
```
> 本仓库 `.cargo/config.toml` 已为 `x86_64-unknown-linux-musl` 配置 `linker = "musl-gcc"`。若不便安装 `musl-tools`，可用现有 musl sysroot 造 `musl-gcc` 包装，或改用下面的 zig 方案。

### 交叉编译（推荐 cargo-zigbuild，自动提供各 target 的 C 交叉工具链）
```bash
cargo install cargo-zigbuild
rustup target add x86_64-unknown-linux-musl aarch64-unknown-linux-musl x86_64-apple-darwin
cargo zigbuild --release --target x86_64-unknown-linux-musl
```

### 通用性与 glibc
- **musl 静态二进制**：无动态依赖，可在任意同架构 Linux（含 CentOS 7 / Ubuntu 18.04 等旧 glibc）直接运行。
- **gnu 二进制**：受编译机 glibc 版本约束（本项目实测需 glibc ≥ 2.34，源于 Rust 运行时 + rayon/pthread，与是否引入 C 无关）。要支持更旧 glibc，请用 musl 目标或在对应旧系统上编译。
- 架构需匹配（x86_64 二进制不能在 arm64 运行）；libdeflate/zstd 的 SIMD 为运行时 dispatch，x86_64 内 SSE2/AVX2 安全。

### 纯 Rust 无 C 构建（可选）
若目标环境完全无 C/C++ 工具链，可移除 `libdeflater`/`zstd`/`bsc`（libbsc）依赖，仅保留纯 Rust 后端（brotli/lz4/flate2/bzip2/xz2）：功能与格式不变（.grz 与旧文件互读不受影响），但 deflate/zstd 吞吐下降，且失去 libbsc 在 QUAL/TAGS 上的收益（实测 rn_sample 约 −4.5%）。libbsc 为 C++ 依赖，构建需 `g++`/`clang++`（见 [`build.rs`](build.rs)）。

## 使用
```bash
grz compress <in> [-o out] [-f] [--format fastq|sam|bam|vcf]
              [--vblock-mb F] [--compressor auto|stored|flate|brotli|lz4|zstd]
              [--level N] [--threads T] [--no-checksum] [-r ref.fa | -R ref.fa]
grz compress --paired <R1> <R2> [-o out.grz]   # paired-end FASTQ 打包为单个 .grz
grz decompress <in.grz> [-o out] [-f] [--keep-name] [-r ref.fa]
              [-p|--plain-text] [--threads T] [--level L]   # 默认输出 gzip；-p 纯文本；并行解压
grz verify <in.grz> [-r ref.fa]
grz info <in.grz>
```

### IO 进度条（`-v`，可选）
- **默认不显示**：不加 `-v` 时输出与既有行为完全一致。
- **`-v` 启用**：按输入文件总大小在 **stderr** 绘制单行进度条，实时显示 `已处理/总字节数、百分比、传输速率、ETA`；宽度自适应终端（ioctl `TIOCGWINSZ`，回退 `COLUMNS`/80），宽度预算按**终端显示列数**计算（中文等全角字符记 2 列），整行始终不超过终端宽度并用 `\r`+`ESC[2K` 原地刷新，刷新频率不超过 10 次/秒。
- **自动降级**：输入文件 < 1MB、stderr 不是 TTY（被管道/重定向）、或总大小未知（stdin）时，不显示进度条，仅在结束时输出一行最终统计（`gz: 压缩 x: 已处理 ... / 总计 ...，用时 ...，平均 .../s`）。
- **空间不足时的取舍顺序**：先舍弃速率/ETA，再舍弃条形（`[===]`），最后才是标签/百分比；数值字段定宽对齐，因此各帧布局稳定、不会左右抖动。例如 80 列 + 长文件名仍保留条形：
  `压缩 t_SRR123456_1.fastq: [=================>       ]  70.0%   9.0 MiB/12.9 MiB`
- **消息折行**：汇总/告警等人类可读行在 TTY 下按显示列数在空白处折行并缩进续行（避免中文宽字符导致的硬折行错位）；被管道或重定向时保持单行，便于日志解析。
- 覆盖 `compress`（含 `--paired`，两个输入共享总大小）、`decompress`（流式与缓冲路径）、`verify`、`info`；`-q` 与 `-v` 同时给出时以静默优先。

### 解压输出格式（默认 gzip）
- **默认**：文本格式（FASTQ/SAM/VCF）解压输出 **gzip 压缩**；仅显式 `-p/--plain-text` 才输出**未压缩纯文本**。BAM 始终输出 **BGZF**（`.bam`），`-p` 对其无效（会打印提示）。
- **输出扩展名**：默认 gzip → 以 `.gz` 结尾；`-p` → 去掉 `.gz`；BAM → `.bam`。
- **命名规则**（未给 `-o` 时）：取容器内记录的原始名（`--keep-name`）或“输入去掉 `.grz`”，再按模式调整扩展名。
  - `a.fastq.grz` 默认 → `a.fastq.gz`；`-p` → `a.fastq`。
  - `a.fastq.gz.grz` 默认 → `a.fastq.gz`；`-p` → `a.fastq`。
- **给定 `-o`**：路径按字面使用；编码仍由默认(gzip)/`-p`(plain) 决定。
- **覆盖**：输出已存在需 `-f`，否则报错退出码 1。
- **输入处理**：`.fastq` 与 `.fastq.gz` 在压缩时都先得到纯文本 FASTQ 存入容器；解压时再按上述模式决定输出 gzip 或纯文本。
- **错误处理**：输入不存在/不可读 → 退出码 3；容器损坏/校验失败 → 退出码 2；输出已存在 → 退出码 1；参数错误 → 64。

示例（前后对比）：
```bash
# 旧行为：默认解压为纯文本
grz decompress a.fastq.grz -o a.fastq            # 纯文本

# 新行为：默认解压为 gzip；要纯文本需 -p
grz decompress a.fastq.grz                       # -> a.fastq.gz（gzip）
grz decompress a.fastq.grz -p                    # -> a.fastq（纯文本）
grz decompress a.fastq.gz.grz                    # -> a.fastq.gz（gzip）
grz decompress a.fastq.gz.grz -p                 # -> a.fastq（纯文本）
```
示例：
```bash
grz compress sample.vcf --threads 8            # -> sample.vcf.grz
grz compress sample.bam --compressor flate -3  # BAM: BGZF 解码→列式转置→压缩
cat sample.fq | grz compress - --format fastq -o -   # 流式管道

# 解压：文本默认输出 gzip；-p 才输出纯文本
grz decompress sample.fq.grz                   # -> sample.fq.gz（gzip，默认）
grz decompress sample.fq.grz -p                # -> sample.fq（纯文本）
grz decompress sample.vcf.grz -o sample.vcf.gz # 显式命名（内容仍为 gzip）
grz decompress sample.bam.grz -o sample.bam    # BAM 恒为 BGZF .bam（-p 无效）

grz info sample.vcf.grz                        # 元数据 + 首个 VBlock 的 Section 分解

# 参考差分（ART）+ gpos：比对到参考的 BAM 只存与参考的错配，进一步压缩
grz compress sample.bam -r ref.fa -o sample.art.grz
grz decompress sample.art.grz -r ref.fa -o sample.bam   # 需同一参考（摘要校验）
grz verify sample.art.grz -r ref.fa
```

### 参考差分编码（ART / FASTQ-REF）与 gpos
- **BAM 默认 = 数据自建参考（self-ref）**：无 `-r` 时 BAM 走"逐 VBlock 首读模板库 + 逐读差分"（**无需外部基因组**；解压自动识别、零参数）——= genozip REF_INTERNAL 的默认行为。rep.bam 实测总 −5.4%、序列 −14.5%；稀疏合成（1.00 reads/pos）−5.6%。`-r` 切外部参考 ART 差分（下）。
- **gpos**：BAM 的 `POS/REFID/NEXT_POS` 列用 zigzag-varint 前向差分（相邻坐标差很小），显著压缩。
- **ART（BAM/SAM）**：提供 `-r ref.fa`（外部参考）时，**BAM/SAM** 的 `SEQ` 只存“与参考的错配 + 插入/软剪碱基”，解压时用参考重建。参考以 `xxh3` 摘要绑定到容器（**默认不内嵌参考本体**，避免容器膨胀），用错/缺参考会报错（退出码 2）。实测（读段取自参考的 20k×100bp）：BAM 3.01x → **3.28x**；SAM 6.69x → **38.6x**（SEQ 段压缩后 −99.7%），且原始字节级还原。
- **FASTQ 参考比对存位置（`FastqWithRef`）**：同一 `-r` 对 FASTQ 生效——内置 minimizer 比对器（K=20/W=8/步长4，排序数组索引 + 重复过滤；mm10 索引 38s/8.2GB）把 reads 对齐到参考，对齐成功的读 `SEQ` 段只存"位置 + 错配列表"，未对齐/含 indel/剪接的读记录级回退字面存储（flag 自描述，无损不依赖对齐质量）。解压同样需 `-r`（或压缩时 `-R` 内嵌）。实测（单端，md5 对账通过）：
  - mouse RNA-seq × mm10：**8.47 → 5.37 MB（−36.6%）**，SEQ 段 payload −50%（比对率 80.3%，剪接读 v1 不支持、以高错配字面/差分兜底）；
  - 人 ATAC × GRCh38.p14：2.18 → 1.79 MB（−17.6%）；
  - 人 WGS × GRCh38.p14：5.76 → 5.39 MB（−6.4%，WGS 读间冗余本就被 LZMA 吃透，参考增量小）。
- **内嵌参考（`-R`）**：`grz compress x.bam -R ref.fa` 会把参考 FASTA（zstd 压缩）打包进 `.grz`，之后 `grz decompress x.bam.grz` **无需再指定 `-r`**（自包含，便于分发；逻辑同 genozip 的 `-E`、大小写区分外部/内嵌）。代价是容器增大（约参考的 zstd 体积，实测 20MB 参考 → +6.07MB；人类基因组 3.2GB → 约 +800MB–1GB）；默认 `-r` 不内嵌以节省空间。`-r` 与 `-R` 互斥。

### md5 分发清单（`.grz.md5`）
- **压缩时默认生成** `<输出>.md5`（`--no-md5` 关闭），标准 GNU md5sum 格式（text 模式，`md5sum -c` 直接可用）：
  - 第一行：`.grz` 本身（分发产物完整性）；
  - 之后每行一个**内容物**（解压明文，即 `zcat 原文件.gz | md5sum` 的值；paired 为 R1/R2 两行）。
- **设计原则**：md5 锚定**内容物**而非 gzip 容器字节——同一份明文可由任何 gzip 实现产生字节不同但解压结果相同的合法 `.gz`（实测 gzip CLI ≠ zlib ≠ libdeflate，且 bgzip 1.25 块边界随版本变化，无法从"header+压缩率"复现原 md5）。默认路径下 gz 文件本身的旧 md5 与重建的 md5 不同，数据同一性由**内容物 md5 相等**证明。（注：genozip 对普通 .gz 实测**也只保证内容无损**、.gz 文件字节被重压缩——文件级 md5 变；需要文件级 md5 同一见下文 `--keep-original-gz`。）
- **接收方对账**（`.grz` 与 `.md5` 放在同一目录）：
  ```bash
  md5sum -c a.fastq.gz.grz.md5        # .grz 行；-p 解压后内容行也全绿
  grz decompress a.fastq.gz.grz -p     # -> a.fastq
  md5sum -c a.fastq.gz.grz.md5        # 全绿

  # 默认 gzip 输出模式下，用 zcat 对账内容行：
  grz decompress a.fastq.gz.grz        # -> a.fastq.gz（重建容器，md5 与原 .gz 不同）
  zcat a.fastq.gz | md5sum            # == 清单中的内容行
  ```
- **解压自动对账**：`grz decompress` 时若 `<输入>.md5` 存在，解压完成即自动比对内容 md5，通过则打印 `gz: 内容 md5 对账通过 [...]`，**不符报错并退出码 2**（`--paired` 同样支持，两行按文件名对应）。清单缺失则跳过（兼容旧文件）。

### 字节级同一（`--keep-original-gz` / `-k`，可选）
- **场景**：上游流水线/分发方校验 **.gz 文件本身的 md5**（而非解压内容）。默认列式路径拆 gzip 容器做记录编码（比率好得多），解压重打包 gzip 容器——内容无损但文件级 md5 变。
- **行为**：`grz compress a.fq.gz --keep-original-gz`（或 `-k`）把原文件**整个字节流**原样入容器（`FORMAT_RAW` 直通 codec，不做格式解析）；解压零参数（容器自描述），还原即原文件字节本身，**文件级 md5 不变**。清单内容行同名同 md5。与 `-r/-R` 不兼容（clap 拦截）；明文输入报错（本就字节同一）；BAM 暂不支持。
- **实测代价（atac_hiseq_1.fq.gz，诚实口径）**：identity 3.46MB（1.22x） vs 列式 1.43MB（24.1x）——**+131%**。deflate 流对通用压缩器接近不可压（level 9 仅再省 10KB），已贴近"存原始 .gz 字节"的地板（brotli 地板 3.44MB，差 0.65%）。
- **与 genozip 对照（干净复核口径）**：genozip 对普通 .fq.gz **不提供文件级 md5 同一**——默认解压只保证内容无损（.gz 字节被重压缩，实测 1,733,935 ≠ 原 2,105,090），`--bgzf=exact` 对 plain gzip 无效（is_exactable=false），BGZF+exact 本轮亦未复现。故 `--keep-original-gz` 不是"落后 genozip"，而是 **genozip 没有该能力**；grz 的 RAW 直通是目前唯一验证可行的 plain .gz 文件级 md5 同一手段。

## 库 API
```rust
use genozip_rs::parse::{vcf, sam, bam};
use genozip_rs::pbwt::{self, MissingPolicy};

let vcf = vcf::parse_vcf(&bytes)?;                 // 或 parse_vcf_parallel(&bytes, block)
let sam = sam::parse_sam(&bytes)?;                 // 或 parse_sam_parallel
let bam = bam::parse_bam(&bgzf_bytes)?;            // 或 parse_bam_parallel（含 BGZF 流处理）

let mat = pbwt::build_genotype_matrix(&vcf, MissingPolicy::Fill(0))?; // 或 *_parallel（按样本并行）
let enc = pbwt::encode_pbwt(&mat);                 // 前缀数组 + 排序列 + 单倍型顺序
let back = pbwt::decode_pbwt(&enc);                // 还原矩阵
```
容器：`container::{compress_stream, decompress_stream, verify, info, CompressOptions}`。

## PBWT 约定
- 二倍体：每样本 2 条单倍型。phased `a|b` 保留顺序；unphased `a/b` 升序规范化（`0/1`≡`1/0`）。
- 缺失 `.`：`MissingPolicy::Fill(d)` 填充默认等位基因，或 `Sentinel` 用哨兵值参与排序。
- 多倍体取前两个等位基因（本项目限制，已在文档注明）。

## 性能与横评（现状基线）

> `scripts/bench/cross_eval.sh` 实测（32t、`cross_eval_baseline.csv`）；全表/机制归因/勘误见 [`docs/EVALUATION.md`](docs/EVALUATION.md)；计划与验收见 [`docs/GRZ_TASK_PLAN.md`](docs/GRZ_TASK_PLAN.md)。

| 数据集 | grz | genozip | gtz | xz | grz vs 最优 |
|---|---:|---:|---:|---:|---:|
| mouse_rnaseq (FASTQ 66MB) | **7.87** | 7.76 | 7.60 | 7.65 | **0（grz 即最优）** |
| orf (FASTQ 134MB) | 21.39 | 22.84 | **23.31** | 20.63 | −8.2% |
| rep.bam (BAM, BGZF 17MB) | 2.33 | **2.87** | — | 1.01 | −18.8% |
| bp_1m (VCF 69MB) | 41.55 | **53.05** | 18.49 | 18.54 | −21.7% |

**速度**（压缩墙钟 grz/genozip）：mouse 5.6× · orf 2.6× · vcf 1.7× · bam 1.24×——**速度 + 比率双 P0**。
**内存**：grz BAM 低（全文件 ~9GB vs genozip 106GB）、FASTQ 高（全候选评估各候选持副本）；流式使峰值内存 ≈ `threads×vblock_bytes`。
**解压**：`decompress_parallel`（rayon 并行 VBlock + libdeflate multi-member gzip；808MB FASTQ 实测串行 517s → 并行 60s，**8.6×**，纯解码 152→433 MiB/s）。
**压缩后端**：`--compressor` stored/flate(libdeflate)/brotli/lz4/zstd/lzma/bzip2/bsc（libbsc 上下文混合，仅 QUAL/TAGS）；`auto` 逐段择优。

## 压缩率横评（同一份真实数据，各工具同级或最强档）

样本：ORF 靶向测序 R1 **40 万条 reads，明文 134,400,000 字节（128.2 MiB）**；全部工具压同一份明文，单文件、单线程（grz/pigz 除外）。
所有数字为本机实测（128 核 Linux，2026-12）；genozip 可本机运行（cross_eval 基线入库），最新全表见 [`docs/EVALUATION.md`](docs/EVALUATION.md)。

### 单文件对比（R1）

| 工具 | 档位 | 体积 (MiB) | 压缩率（明文/压缩） |
|------|------|----------:|---------:|
| gzip | -6 | 11.40 | 11.24x |
| gzip | -9 | 10.78 | 11.89x |
| zstd | -6 | 10.95 | 11.71x |
| zstd | -12 | 9.21 | 13.92x |
| zstd | -19（强） | 7.21 | 17.78x |
| brotli | -q 6 | 9.54 | 13.44x |
| brotli | -q 11（强） | 6.30 | 20.35x |
| xz | -6 | 6.75 | 18.99x |
| xz | -9e（强） | **5.75** | **22.27x** |
| **grz** | auto | 5.99 | 21.39x |
| **grz** | --fast | 6.29 | 20.36x |
| **GTZ 3.0**（Genetalks，已停运） | 默认 | **5.50** | **23.31x** |

### 双端对比（R1+R2 各 40 万条，明文合计 268,800,000 字节）

| 工具 | 方式 | 体积 (MiB) | 压缩率 |
|------|------|----------:|---------:|
| **GTZ 3.0** | R1/R2 各自独立（不支持联合） | **13.46** | **19.05x** |
| **grz** | R1/R2 各自独立 | 15.32 | 16.73x |
| grz | `--paired` 联合编码（名字引用+序列重叠） | 15.84 | 16.20x |

### 结论（诚实记录）

- **grz auto 已追平 xz -9e 的量级**：5.99 vs 5.75 MiB（差 4%），而压缩快约 20×（8.8s/32 线程 vs 188s 单线程）、解压快一个数量级。极限比率冷归档仍可选 xz -9e，但日常场景 grz 已够用。
- **GTZ 3.0 无参考比率互有胜负、数据相关**：ORF 数据 GTZ 好 12%（23.3x vs 20.8x）、ATAC 好 9.3%、mouse RNA-seq 仅好 1.7%；但 wgs_aviti（Element AVITI 新测序仪）grz 反超 **2.1×**（GTZ 2020 年版对新平台数据水土不服）。GTZ 也有 FASTQ 参考模式（`--ref`，默认打包参考、自包含）——mouse × mm10 实测 GTZ 7.29 MiB vs grz 5.37 MiB，**grz 参考模式好 26.3%**（见 EVALUATION.md §3b）。GTZ 的历史价值在下游生态（STAR/hisat2/bwa 直读 .gtz），已随公司停运不可得。
- **本数据上 `--paired` 联合编码暂不敌 R1/R2 各自独立**（15.84 vs 15.32 MiB）：bzip2/LZMA 列式压缩变强后，联合编码的 mate 窗口开销不再划算——联合编码路径待重新评估。
- **genozip 官方宣称 2–5x better than gzip**（GitHub README/作者 seqanswers 回复/ABACBS 报告）；本数据上 grz 对 gzip -6 为 1.85×（20.79x vs 11.24x），在其宣称区间内。
- 复现命令与各档位见仓库 `scripts/`（待补充）与上表档位列。

### BAM 全文件三方对比（实测，2026-12）

样本：SRX25620975.bam（22.71 GB BGZF，12 亿条记录，人源靶向数据；参考 GRCh38.p14/GENCODE v49）。

| 工具 | 档位 | 体积 | vs 原 BAM | 压缩耗时 | 峰值内存 |
|------|------|-----:|----------:|---------:|---------:|
| **genozip 15.0.11** | 默认（无参考） | **8.44 GiB** | **2.51x** | **4:30** | 106 GB |
| **grz** | auto + `-r`（ART 差分 + 64MB VBlock 档） | 10.11 GiB | 2.09x | 7:01（32 线程） | 30 GB* |
| samtools 1.25 | `view -C`（默认 CRAM） | 12.92 GiB | 1.64x | 6:48（16 线程） | 1.0 GB |

\* grz 内存已修复：现默认 16MB VBlock 档 ~9 GB（比率约 −1.5%）；该次运行用 64MB 档。grz 行为 self-ref 前的 ART 档——self-ref 现为默认无参考模式，全文件尚未按 self-ref 重跑。

**诚实结论**：grz 比 CRAM 小 21.8%（解压经内容 md5 自动对账，逐字节无损），但 **genozip 无参考模式两者都赢**（比 grz 小 16.5%、比 CRAM 小 34.7%），且快 93×（vs grz）、自带无损自检。grz 的差异化在自主可控（纯 Rust）、审计链、内存可控（genozip 峰值 106GB）与压缩速度改进空间。详见 `docs/EVALUATION.md` §4/§8。

## 测试与数据
```bash
cargo test                                   # 149 项：单元/集成/属性/并行=串行/损坏检测/端到端
cargo run --release --example gen_data -- /tmp/data 20261014   # 可复现样本生成
./scripts/perf_report.sh /tmp/perf 8         # 一键端到端性能报告
./scripts/bench.sh --quick                   # criterion
```

## 模块
| 模块 | 职责 |
|------|------|
| `main.rs` | CLI（clap）：compress/decompress/verify/info、退出码、日志 |
| `container.rs` | 自研 .grz 流式读写 + rayon 并行分块 + 三级校验 + 元数据 |
| `parse/` | `FormatCodec` trait；`fastq/sam/vcf/bam` 解析、列式转置、并行解析、BGZF |
| `coder.rs` | 字段级可逆变换（raw/delta/acgt2bit） |
| `compress.rs` | 通用块压缩（stored/flate/brotli/lz4 + auto 择优） |
| `pbwt.rs` | 单倍型矩阵 + PBWT 前缀数组编码/解码 + 缺失策略 + 并行 |
| `synth.rs` | 固定 seed 合成数据（VCF/SAM/BAM/FASTQ） |
| `varint.rs` / `error.rs` | 变长整数 / 错误与退出码 |

## 已知限制
- BAM 往返为**原始 BAM 字节级**一致（含 bin、tag、SEQ 4-bit 填充 nibble）；输出的 `.bam` 是合法 BGZF，但压缩块边界可能与原文件不同（任何再压缩的固有性质，与 Genozip 一致）。
- ART 差分要求解压时提供**同一参考**（容器存参考 `xxh3` 摘要并校验）。
- 文本格式要求规范换行（记录以 `\n` 分隔；末尾换行可选，已按 `original_size` 处理）。
- PBWT 跨站点存在依赖，编码本身以串行排序为主；并行用于矩阵构建与（大 k）排序。
- 未实现 Genozip 的 `--deep/--bamass`（FASTQ↔BAM 联合压缩）。

## 贡献

欢迎提交 issue 与 PR。贡献前请阅读 [`CONTRIBUTING.md`](CONTRIBUTING.md)，并确保本地通过：

```bash
cargo fmt --check
cargo clippy --all-targets -- -D warnings
cargo test
```

## 许可证

本项目采用 [MIT License](LICENSE)。`genozip-rs` 是独立的教学/研究实现：不复制 Genozip（Genozip Limited 商业许可）源码、不做字节兼容、不实现任何激活/许可证/网络校验。
