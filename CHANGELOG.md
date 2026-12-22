## [0.3.0] - 2026-12-22

### Added
- **BAM 数据自建参考（self-ref）= 默认**（`0a585fa`，同轮反转去 flag）：逐 VBlock 首读模板库（`SEQ_TMPL`=67，ASCII 列式、首现序）+ per-record 差分（`SEQ`=61：SR_LIT/SR_MATCH/SR_DELTA）+ 扁平流（`SEQ_PACKED`=65：unmapped + 长度不符）。**无 flag、无外部基因组**（解压 `bam_reconstruct` 按 SEQ_TMPL 自动识别）。机制 = genozip REF_INTERNAL（数据自建参考、单遍 first-read-as-reference）。编码修复：unmapped 从 blob 分流入扁平流 + 模板 ASCII（比 4bit 小 ~17%）。rep.bam 实测总 −5.4%（7,740,855→7,323,219，18.13x）、序列 −14.5%；稀疏合成（1.00 reads/pos）−5.6%——重复率全区间赢、机制对重复率不敏感，故转默认、删 `--self-ref` flag（`Bam` 全序列 codec 留作旧文件解压）。verify 无损（32 VBlock/513 Section）+ 103 单测。
- **libbsc 上下文混合接入 QUAL/TAGS**（`5d9387f`，Apache-2.0，vendored `bsc/`）：高熵列 BWT+QLFC 上下文混合替代 bzip2/lzma。干净 A/B：BAM rn_sample −4.53%、mouse_rnaseq −4.75%（QUAL 段 −18.3%，mouse 上 grz 反超 genozip）。门控仅 QUAL/TAGS 段（BAM 62/63、FASTQ 5、SAM 41/42）；SEQ/READ_NAME 仍 LZMA。约束：含 Bsc 段（compressor id=7）的 .grz 需启用 libbsc 的构建解压。
- **DnaCtx SEQ order-2 上下文模型**（`7dc2ffb`）：order-2 上下文模型 + range 编码，接入 SEQ_PACKED 候选。
- **cross_eval 固定横评管线**（`359c9d4`，`9e94e07` 加 grz-sr 行）：FASTQ(mouse_rnaseq, orf) · BAM(rep.bam) · VCF(bp_1m) × grz/genozip/gtz/xz；hyperfine 计时/内存 + 解压 md5 完好性；基线入库（`cross_eval_baseline.csv`）。
- **文档整理**：删 PERF_REPORT（过时+占位符）；GENOZIP_PARITY 并入 EVALUATION；CODEC_OPTIMIZATION 耐久内容入 FORMAT（codec 架构 + Bsc 约束）与 GRZ_TASK_PLAN（设计注记）；GRZ_TASK_PLAN 重构为权威计划（速度+比率双 P0 + 验收标准框架 + reads/pos 测试矩阵）。

### Added
- **`--keep-original-gz` / `-k`：保留原 .gz 文件字节（文件级 md5 同一，可选）**：`.gz` 输入把原文件整个字节流原样入容器（新 `FORMAT_RAW=5` + `src/parse/raw.rs` 直通 codec，`scan_vblock` 按字节切块/单段 RAW_BLOB），解压零参数还原原文件字节（输出名恒用容器内原始名，流式路径回退缓冲路径取 footer 原名）。与 `-r/-R` clap 冲突拦截；明文输入报错；BAM 暂不接入。清单内容行保留 .gz 原名与原文件 md5。实测（atac_hiseq_1.fq.gz，删原文件后 cmp 字节级一致）：1.22x vs 列式 24.1x（+131%），已贴近"存原始 .gz 字节"地板（brotli 地板 3.44MB，差 0.65%）。**对照（干净复核）**：genozip 对普通 .gz **不提供文件级同一**（默认/`--bgzf=exact` 均重压缩 .gz 字节、仅内容无损）——本参数非"追平 genozip"，而是填补 genozip 不具备的能力；先前"genozip 兼得字节同一"系有缺陷实验假阳性（容器名写错致 genounzip 静默失败 + 比对未动原文件），已勘误。测试：raw codec 单测（切块/往返/结构拒绝）+ roundtrip 多 VBlock 集成。

### Changed
- **参考参数重设计（genozip 式大小写语义）**：`-r/--reference` = 外部参考（解压需同一参考；等价 genozip `-e`），`-R/--embed-ref <PATH>` = 参考 zstd 打包进 .grz（解压免参考、自包含分发；等价 genozip `-E`），二者互斥（clap conflicts）。删除 `--embed-reference` 长参数——0.2.0 昨日才引入、无存量依赖，不保留兼容别名。decompress/verify 的 `--reference` 同步获得 `-r` 短选项；NeedsReference 错误消息改为格式无关并提示 `-R`。

### Added
- **FASTQ 参考比对存位置（`FastqWithRef`，`--reference` 对 FASTQ 生效）**：内置 minimizer 比对器（`src/aligner.rs`：K=20/W=8/步长4 规范 k-mer，排序数组索引 + 重复过滤；mm10 索引构建 38s/8.2GB），对齐成功的读 SEQ 段只存"参考位置 + 错配列表"，未对齐/含 indel/剪接的读记录级回退字面存储（flag 自描述；无损不依赖对齐质量，错配率阈值 max(2, n/4) 兜底）。参考以 xxh3 摘要绑定容器（复用 BAM ART 机制），解压需 `--reference` 或 `--embed-reference`。实测（md5 对账通过）：mouse RNA-seq × mm10 **8.47 → 5.37MB（−36.6%）**、比对率 80.3%；人 WGS × GRCh38.p14 5.76 → 5.39MB（−6.4%）。`--paired` + `--reference` 暂显式报错（此前静默忽略）。
- **VBlock 默认自适应**：`--vblock-mb 0`（新默认）= 输入磁盘大小/128，钳制 [4, 16]MB——大 VBlock 给 LZMA/bzip2 更长上下文（BAM 实测 4→16MB 比率 −3.7%），/128 保证并行度，4MB 下限保持小文件行为不变（零回归）。上限取 16MB 而非 64MB 是内存考量：BAM 全文件实测 64MB 上限时峰值 30GB，16MB 约省 3/4 而比率只让 ~1.5%；极限比率+内存充裕可显式 `--vblock-mb 64`。
- **BAM vs CRAM 全文件实测（22.71GB BGZF、12.0 亿条记录、GRCh38.p14 参考）**：**grz 10.85GB（18.13x） vs samtools 1.25 默认 CRAM 13.87GB——grz 小 21.8%**，解压内容 md5 对账逐字节无损。代价：压缩 7h/32 线程 vs CRAM 6.8min/16 线程，峰值内存 30GB vs 1GB。README 横评同步更新（grz auto 6.17MiB/20.79x 追平 xz -9e 量级；paired 联合编码暂不敌独立压缩，已诚实记录）。
- **bzip2 压缩器（id 6，`--compressor bzip2`）**：BWT+Huffman 容器，与 LZMA 互补——实测质量/标签类列上更优（BAM QUAL −11.8%、TAGS −26.6%、CIGAR −25.5%；FASTQ QUAL +7~11%），SEQ/NAME 类仍由 LZMA 胜出；auto 候选集加入后按 section 各取最优。6 组 FASTQ 实测整体 +0.4~7.2%（amplicon +7.2% 最大），BAM 2M-reads 样本整体 −5.6%（19.40→18.31MB）。
- **Monochar codec（id 4）**：全同字节 section（整段同一碱基/质量档，如全 N 序列、恒定 QUAL）用 2 字节表示，`pick` 时优先于 acgt2bit/fqz；BAM SEQ_PAD 恒 0 列实测直接压到 2 字节。

### Fixed
- **BAM 压缩峰值内存 30GB → ~9GB（32 线程）**：① 参考加载改流式逐行解析（`Reference::from_fasta_read`，与 `from_fasta` 语义一致含 CRLF/末行无换行/空行等价性测试）——消除"全量读入+解析副本"的 2× 峰值（3.2GB 参考 6.4GB → 3.3GB）；② 内嵌参考解压路径同样改流式（zstd stream 解码 → 逐行解析）；③ 自适应 VBlock 上限 64→16MB（每任务流水线内存随 VBlock 线性涨）。实测 12.5M 记录 BAM × 人参考：4MB VBlock 5.6GB、16MB 9.0GB。
- **BAM 压缩死循环（回归自 0.2.0 的 VBlock 扫描修复）**：`bam_scan` 块满 break 后误入"需要更多输入"分支返回空 span——调用方永不消费缓冲、缓冲无限增长、CPU 100% 空转（40MB 样本 >900s 无输出）。现块满必须返回 span；新增扫描器单测 + 多 VBlock 端到端往返测试（此前单元测试未覆盖流式块满路径）。
- `info` 的压缩器/codec 名显示：补 lzma(5)、bzip2(6)、monochar(4) 映射（此前 LZMA/Monochar 胜出的 section 显示 "?"）。

### Changed
- **档位参数治理**：`--max-ratio` 改名 **`--best`**（语义 = 最高比率档，输出与旧名逐字节一致）；`--fast` 从用户面撤销（probe-then-fix 保留为内部机制：非 BAM 全格式默认、>1GiB BAM 自动启用）；bench fast 模式退役。
- **probe-then-fix 默认化**（R2a）：非 BAM 全格式首块 1MB 子段探测胜者、后续单路编码（BAM 排除——实测体积税 +5.54% 不值）。体积税 default ≤0.016%、best ≤0.21%；CPU：atac/mouse 反超 genozip。

### Performance
- **R1 填-扫分离**（`compress_stream`）：修每块二次方重扫，orf scan 3.6→0.08s；6 数据集 `.grz` 逐字节不变，压缩 wall 自比 −48~−57%。
- **R3 BGZF 成员并行**（`bam.rs` libdeflate + `OutFlavor::BgzfMember`）：BAM 解压 4.29→1.42s（−67%），较 genozip 从 +91% 落后变 −46% 领先；还原 BGZF 体积 +1.6%（genozip +3.5%）。
- **R4 VCF 解压内存**：`unpack_columns_flat` 扁平化（偏移表+借用数据+行直写），32t RSS 686→155MB、wall 0.83→0.34s（genozip 198MB）。
- **R6 VBlock 恒 16MB + 首块探测 1MB 子段采样**：每块固定开销摊薄，大文件压缩 CPU 近半；体积 vs genozip：atac −15.9% / vcf −8.1% / mouse −2.4% / wgs −1.3% / orf +2.1% / bam +10.1%。配套修解压墙钟回归三处：块内 section 并行解码、收尾 member 复用（不再无条件重压末块）、`serialize_sections` 扁平化。
- **R9 libbsc LZP 16/128**（对齐 genozip `codec_bsc.c` 调用参数）：5 个受影响数据集体积全降（−0.14~−0.88%），零回退。
- **R5 大文件输入线**：`gzreader.rs` 新增 libdeflate 多成员 gzip 流式读取器（正向最早 trailer 定界、×8 倍增补料）+ `PrefetchGzReader` 后台预取（4MB 分块、回程缓冲池复用）；big_mouse（531MB、8 成员）read 相 2.20→0.87–0.96s、压缩 wall 6.7→5.32–5.44s。
- **工程收尾（本版主体）**：压缩/解压有界流式窗口（8/16）+ 在途批次，读/编码(解码)/写出重叠，不再整文件攒批；解压输出 gzip 由每 VBlock(16MB) 一成员改为 1MiB 成员、rayon 并行（multi-member 合法，默认 level 保持 6，5 个 FASTQ 还原体积为 genozip 的 92–97%）；明文 md5 与 写盘+文件 xxh3 拆两级专用线程；压缩侧流式 XXH3 去整块副本；线程局部复用 libdeflate Compressor；BAM `bgzf_members` 64KiB 分块并行；解压命令把 rayon 池钉到 `--threads`。7 数据集 `.grz` 逐字节不变、无损/verify/内容 md5 全过、`cargo test` 181/0。实测（32t 同窗）：big_mouse 压缩 6.58→4.27s、RSS 2563→1398MB、CPU 79.5→24.0s（反超 genozip 4.93s/1424MB）；解压墙钟较上版 −10~−30%（wgs/orf/rep_bam/vcf 已快于 genozip；atac/mouse/big_mouse 仍慢约 7–33%，解压 CPU 在 FASTQ/BAM 多数偏高）。已知差距与定位见 README。

## [0.2.0] - 2026-12-08

### Changed
- **可执行文件更名 `gz` → `grz`**：`gz` 与通用工具 gzip 的惯用缩写强绑定，易造成脚本误用与跨系统命名冲突；`grz` 与 `.grz` 容器扩展名一致、无歧义。容器格式、`.grz`/`.grz.md5` 文件名、解压兼容性均不受影响。输出日志前缀同步由 `gz:` 改为 `grz:`。

### Added
- **双端（paired）联合编码**：`--paired` 压缩 R1+R2 时，R2 侧不再是独立压缩，而是引用配对的 R1 块明文消除冗余——① **名字引用**：R2 名字与 R1 逐条相同、仅 mate 尾字符不同（实测 ORF/扩增子数据 100% 成立）时整段置空，解码从 R1 抄回；② **序列重叠**：R2 读反向互补后能在 R1 读中定位到重叠时，只存错位、未覆盖边缘与错配碱基。两端按**相同记录数**逐块同步推进保证一一对应。`FormatCodec` 新增 `to_sections_paired`/`from_sections_paired`（默认回退独立编码）；新容器段用首字节 flag 自描述，旧 paired 文件仍可解压（自动走独立路径）。注意：联合编码后 R2 子容器**不能脱离 R1 单独解压**，必须用 paired 整体解压。
- **QNAME 名字模板编码**：FASTQ 名字按"数字段/字母段"交替切成 token 列，常量列只存一份、数字列存首值+相邻差分（zigzag varint）+游程；与旧拼接格式择优（段首 flag 区分，旧文件零影响）。测序仪结构化名字（公共前缀+定宽序号）典型缩减 >90%。
- **md5 分发清单（`.grz.md5`）**：压缩时默认生成（`--no-md5` 关闭），标准 GNU md5sum 格式，记录 `.grz` 本身与**内容物**（解压明文，等价 `zcat 原文件.gz | md5sum`）的 md5；`gz decompress` 自动对账（清单存在时），不符退出码 2。解决"重建 gz 的文件 md5 与原 .gz 必然不同"（任何 gzip 实现/级别都无法从内容复现原容器字节，GTZ/genozip 亦然）场景下的分发审计问题：数据同一性由内容物 md5 证明。`Stats` 新增 `content_md5` 字段（库 API）。paired 清单含 R1/R2 两行内容物，解压时分别对账。
- **`--fast` 快速压缩（opt-in 选择器）**：默认 `auto` 对每个字段试 5 种压缩器取最小；`--fast` 改为首块探测各字段胜者压缩器、后续块单路编码，省去逐块 5 路试探。实测比率仅 +0.3–0.5%、压缩提速约 1.5×，适合吞吐优先场景。默认关闭，不影响现有行为。
- `--embed-reference`：ART 压缩时可选把参考 FASTA（zstd 压缩后）内嵌进 `.grz`，解压无需外部 `--reference`（自包含，便于分发）；`FORMAT_VERSION` 升到 3，reader 兼容 v2。
- 可选 IO 进度条（`-v` 启用）：按输入文件总大小在 stderr 显示单行进度条（已处理/总字节、百分比、速率、ETA），宽度自适应终端，刷新 ≤10 次/秒；输入 <1MB、stderr 非 TTY 或总大小未知（stdin）时自动降级为仅输出最终统计。默认模式输出不变。

### Performance
- **paired 压缩并行化**：联合编码的 R1/R2 块改为批量 rayon 并行编码（块间独立、collect 保序保证输出确定），20 万条读/端实测 15.3s → 4.0s（约 3.8×），且快于两端独立压缩之和。
- **paired 解压并行化**：解码与 gzip 重压缩均并行（R2 用同索引 R1 明文作 mate 窗口），实测 5.5s → 1.0s（约 5.2×）；gzip 输出模式已接近纯文本解压速度。
- 内存占用：压缩峰值 RSS 约 60–90 MB（默认 8 线程/4MB 块），解压约 18 MB；可用 `--threads`/`--vblock-mb` 下调（`--threads 1 --vblock-mb 0.5` 实测约 14 MB）。

### Fixed
- 进度条每刷新一次就另起一行（而非原地刷新）：宽度预算此前按字符数而非终端显示列数计算，中文标签（如 `压缩 xxx.fastq`）每个全角字少算 1 列，导致整行超出终端宽度触发自动折行。现改为按显示列数（依赖 `unicode-width`）布局，并预留 1 列余量 + 用 `\r` + `ESC[2K` 清行，保证单行原地刷新。
- 进度条在 80 列 / 较长文件名下条形（`[===]`）整体消失：降级顺序改为先舍弃速率与 ETA、再舍弃条形，且数值字段定宽对齐（`human_bytes_fixed`），使各帧布局稳定；60/80/100/120 列下条形全程保留，仅极窄（<~45 列）时才退化为紧凑文本。
- 汇总/告警等含中文的一行消息在终端里被硬折行（如 `已压缩 ...` 在 80 列下断成错位两行）：新增 `eprintln_wrapped` / `println_wrapped`，TTY 下按显示列数在空白处折行并缩进续行，管道/重定向时仍保持单行便于日志解析。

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
