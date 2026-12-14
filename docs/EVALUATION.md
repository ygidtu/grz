# grz 评测与归因（vs genozip）

> **本文是什么**：grz 对 genozip / GTZ / 通用工具的**实测状态** + 差距的**机制归因**。
> 改进路线、优先级、验收标准 → [`docs/GRZ_TASK_PLAN.md`](GRZ_TASK_PLAN.md)；容器格式 → [`docs/FORMAT.md`](FORMAT.md)；现状数字基线 → `scripts/bench/cross_eval_baseline.csv`。
> **证据分级**（全文强制）：[实测]（本仓库，条件见各节）/ [源码] / [文献]（附 DOI/PMID）/ [推断] / [缺失]。铁律：不把 [推断] 写成结论；查不到标 [缺失]，不编数字。
> **环境**：128 核 Linux x86_64 / 251GB RAM；grz 0.2.0+（libbsc vendored，基线构建）；genozip 15.0.11（conda，2024-06 签发 license，15.0.73/101 拒绝）；GTZ 3.0.0（faketime 绕证书）；samtools 1.25。
> **历史表口径**：§1–§6 多为 libbsc/self-ref 接入**前**基线（各节标注日期），作为证据档保留；现状看 §0。

## 0. 现状快照（cross_eval，2026-12-11，32t）

| 数据集 | grz | genozip | gtz | xz | grz vs 最优 |
|---|---:|---:|---:|---:|---:|
| mouse_rnaseq (FASTQ 66MB) | **7.865** | 7.760 | 7.601 | 7.653 | **0（grz 即最优）** |
| orf (FASTQ 134MB) | 21.387 | 22.840 | **23.307** | 20.625 | −8.2% |
| rep.bam (BAM, BGZF 17MB) | 2.326\* | **2.865** | SKIP(需ref) | 1.010 | −18.8% |
| bp1m_vcf (VCF 69MB) | 41.551 | **53.050** | 18.489 | 18.544 | −21.7% |

\* rep.bam grz = self-ref 默认（7,323,219B）；旧默认全序列 2.201（7,740,855B）。

- **速度**（压缩墙钟 grz/genozip）：mouse 5.6× · orf 2.6× · vcf 1.7× · bam 1.24×。解压 rep.bam grz 3.99s vs genozip 2.17s（1.8×，[实测]）。**速度 + 比率双 P0。**
- **内存**（峰值 RSS，32t）：grz BAM 低（1915 vs 2748 MiB）、FASTQ 高（mouse 865 vs 481、orf 1670 vs 699，全候选评估）；全文件 BAM grz ~9GB vs genozip **106GB**（~12× 领先，流式 VBlock）。
- **完好性**：16/16 PASS（含 self-ref 默认路径）。
- genozip 跨 run 波动 ~±0.4%（rep.bam 5,967,163→5,946,030）；grz/gtz/xz 对线程数确定。

## 1. FASTQ 压缩率（6 组真实数据，R1 单端，auto，无参考；libbsc 前基线，2026-12）

| 数据集 | 类型 | 明文 | grz | 压缩率 | 压缩耗时 (32t) |
|---|---|---:|---:|---:|---:|
| wgs_aviti | 人 WGS (Element AVITI) | 101.4 MB | 5.76 MB | 17.6x | 9.9 s |
| mouse_rnaseq | 小鼠 RNA-seq | 63.3 MB | 8.47 MB | 7.5x | 10.0 s |
| atac_nextseq | 人 ATAC | 34.9 MB | 2.18 MB | 16.0x | 5.0 s |
| amplicon | 人扩增子 | 63.3 MB | 2.25 MB | 28.1x | 7.1 s |
| atac_hiseq | 人 ATAC (HiSeq) | 34.5 MB | 1.43 MB | 24.1x | 4.5 s |
| orf | 靶向 ORF | 128.2 MB | 6.17 MB | 20.8x | ~8 s |

paired（ORF 双端 268.8 MB）：15.84 MB（16.2x），12.7 s。libbsc 接入后 mouse_rnaseq 8.47→8.05 MiB（§11）。

## 2. 无参考横评（ORF R1，128.2 MB 明文，同一份数据；libbsc 前）

| 工具 | 档位 | 体积 | 压缩率 | 耗时 |
|---|---|---:|---:|---|
| gzip | -6 | 11.40 MB | 11.2x | ~0.5 s（单线程） |
| zstd | -19 | 7.21 MB | 17.8x | ~30 s |
| brotli | -q11 | 6.30 MB | 20.4x | 慢 |
| xz | -9e | 5.75 MB | 22.3x | 188 s（单线程） |
| GTZ 3.0 | 默认 | 5.50 MB | 23.3x | — |
| **grz** | auto | **5.99 MB**（cross_eval；libbsc 前 6.17） | **21.4x** | **8.4 s（32t）** |

**定位**：与 brotli -q11/xz -9e 同档（差 4–7%），速度快 1–2 个数量级。对 GTZ 的差距数据相关（ORF −8.2%、ATAC −9.3%、mouse −1.7%、wgs_aviti +111% 反超）。

## 3. FASTQ 参考差分（`-r`，内置 minimizer 比对器；2026-12-09）

| 数据 × 参考 | 无参考 | 参考差分 | 提升 | 比对率 |
|---|---:|---:|---:|---:|
| mouse RNA-seq × mm10 | 8.47 MB | 5.37 MB | **−36.6%** | 80.3% |
| 人 ATAC × GRCh38.p14 | 2.18 MB | 1.79 MB | **−17.6%** | — |
| 人 WGS × GRCh38.p14 | 5.76 MB | 5.39 MB | −6.4% | — |
| 模拟参考源 reads（上限演示） | 6.29 MB | 0.155 MB | **−97.5%** | ~100% |

全部 md5 对账无损。剪接/gap 支持已落地（split + deletion，累计 −4.76%）；v1 限替换+缺失（插入回退字面）。比对器 153 μs/读/核；索引 mm10 38s/8.2GB、人基因组 ~50s（磁盘缓存 `~/.cache/grz/`，二次 ~4s）。

**3b. GTZ 参考模式对照**（mouse_rnaseq × mm10）：GTZ 7.29 MiB（`--ref`，默认打包参考、自包含）vs grz 5.37 MiB——**grz 参考模式好 26.3%**。GTZ 无参考横评：wgs_aviti 12.16（grz 5.76，**grz 好 2.1×**，GTZ 2020 版对新测序仪水土不服）、orf 5.50（grz 落后 12%）、atac_nextseq 1.99（落后 9.3%）。GTZ 历史价值在下游生态（STAR/hisat2/bwa 直读 .gtz），随公司停运不可得。

## 4. BAM 全文件三方对比（22.71 GB BGZF，12.0 亿条，人源靶向；self-ref 前基线，2026-12-09）

| 工具 | 模式 | 线程 | 体积 | vs 原 BAM | 压缩耗时 | 峰值内存 |
|---|---|---:|---:|---:|---:|---:|
| **genozip 15.0.11** | 无参考 | 32 | **9,126,646,810 B（8.50 GiB）** | **2.32x** | **489s** | 106 GB |
| genozip 15.0.11 | 无参考 | 128 | 8.44 GiB | 2.51x | 4:30 | 106 GB |
| genozip 15.0.11 | + GRCh38 | — | 9.94 GiB | 2.14x | 8:00 | — |
| grz | ART 参考差分 + 64MB VBlock | 32 | 10.11 GiB | 2.09x | 7:01 | 30 GB* |
| samtools 1.25 | 默认 CRAM（参考） | 32 | 13,872,978,233 B（12.92 GiB） | 1.53x | 454s | 1.0 GB |

\* grz 内存已修复至 ~9 GB（16MB VBlock 档，比率让 ~1.5%）。grz 行为 self-ref 前 ART 档；self-ref 现为默认无参考模式，全文件尚未重跑。

**genozip 无参考 BAM 全场最优**（比 grz 带参考小 16.5%、比 CRAM 小 34.7%），且 genozip BAM+参考模式在全文件上也不划算（9.94 vs 8.44，+18%）——其参考模式对本数据 48% unmapped 负收益。grz 对 CRAM 的 −21.8% 优势成立。**CRAM 参考依赖**：默认 `-T` CRAM 无正确 reference 不可恢复（错误参考 → decode slice 失败 exit 1）；samtools 从 @SQ UR: 自动加载有掩盖效应；grz ART 以 xxh3 摘要绑定（错误参考明确拒绝 exit 2）+ `-R` 内嵌自包含。

## 5. 内存概览（峰值 RSS，32 线程）

| 场景 | 峰值 |
|---|---|
| FASTQ 压缩（无参考） | ~0.2–0.6 GB |
| FASTQ + 参考压缩（人基因组） | **16.6 GB**（参考 3.3 + 索引 ~10 + 流水线） |
| BAM + 参考压缩（16MB VBlock 默认档） | **~9 GB** |
| 解压（无参考文件） | ~0.1–2 GB |
| CRAM 压缩（对照） | 1.0 GB |

VBlock 大小不增峰值内存（参考主导）；`--threads`/`--vblock-mb` 可线性下调。流式使峰值 ≈ `threads×vblock_bytes`。

## 6. CPU / 时间特征

- **压缩 = 全候选评估**（codec 选型 × 压缩器逐 section 试压取最小）：CPU 密集、按 VBlock 并行，墙钟随线程近线性；`--fast` 首块探测省 ~30%、比率 +2%。
- BAM 全文件吞吐：grz ~48k 记录/s（32t）vs CRAM ~2.9M 记录/s（16t）。
- **解压快**：FASTQ ~250 MB/s；BAM 22.7 GB 解压+md5 对账 1:28（32t）。`decompress_parallel`（rayon + libdeflate multi-member gzip）：808MB FASTQ 容器串行 517s → 并行 60s（8.6×），纯解码 152→433 MiB/s。

## 7. rep.bam 机制 dissect（BAM 差距归因；2026-12-10，[实测]+[源码]）

> 用容器 header dump（`genounzip --show-headers`）+ 决定性复现 + genozip 源码，拿到 genozip rep.bam 段级结构，修正 BAM 差距归因。

### 7.1 勘误："0.26 bits/base" 是伪目标

此前把 genozip rep.bam NONREF 段 `z_len=1,483,217 B` 除以**全部** 45,775,596 碱基 = 0.259 b/bp，当成"genozip 序列魔法"终点线追了一整天。**事实**：NONREF 只装 **unmapped 读**（`flagstat`：mapped 408,358 条/35.1M 碱基 52.4%；unmapped 371,642 条/10.6M 碱基 47.6%；NONREF txt 10,646,364 ≈ unmapped 碱基数）。**正确** NONREF = 1,483,217×8 / 10,629,238 = **1.116 b/bp**——普通 LZMA-on-DNA，无魔法。

### 7.2 决定性复现

unmapped 读序列 ASCII（`samtools view -f 4`）10,629,238 B ≈ NONREF txt；+ `xz -9` = **1,479,884 B ≈ NONREF z 1,483,217（差 0.2%）**。→ NONREF 就是"只压 unmapped 读序列"，标准工具即复现。源码 `codec_acgt.c` 为朴素 2bit+LZMA（论文 S6 自述"比 lzma 差 5%、快 25×"）。

### 7.3 genozip rep.bam 段级结构（总 5.97 MB，`aligner=0 ref="" dts_ref_internal=1`）

| 段 | z_len (B) | 含义 |
|---|---:|---|
| FIELD/NONREF | 1,483,217 | unmapped 读序列（2bit+LZMA）|
| SEC_LOCAL（246 字段段）| 1,463,999 | 各字段压缩体 |
| FIELD/DOMQRUNS | 946,399 | 质量 run 建模 |
| FIELD/DIVRQUAL | 488,569 | 质量 |
| SEC_REFERENCE | 349,734 | **内部参考序列片段**（读覆盖区）|
| FIELD/QUAL | 279,153 | 质量 |
| FIELD/SQBITMAP | 129,006 | **匹配/失配 run 位图**（txt 1.42 MB）|
| FIELD/P0OS0 | 123,420 | 位置 |
| FIELD/SEQMIS_A/G/C/T | ~20 KB×4 | **按参考碱基分组的失配流** |

**关键**：mapped 读（35.1M 碱基）不在 NONREF，而由 SEC_REFERENCE+SQBITMAP+SEQMIS+位置编码——**参考式压缩**。源码 `sam_header.c:596`（无 --reference 默认 `REF_INTERNAL`）、`cross_eval.sh` 实证 genozip 未带 --reference——REF_INTERNAL 是内建默认、**差距公平**。

> [已坐实·源码] SEC_REFERENCE 来源 = **数据自建、单遍**：genozip 无参考缓存、`ref=""`、@SQ 无 UR:。`sam_seq.c:601-633`——压缩时每条 mapped 读沿 CIGAR 走位点，**首次到达某位点就把该读自己的碱基写进参考**（`ref_set_nucleotide`，612 行），后续同位点读逐碱基对比（同→SQBITMAP SET；异→写 SEQMIS 按参考碱基分组），参考压实（reference.c:1099）存 SEC_REFERENCE。故参考 = **每位点第一个读当参考碱基（first-read-as-reference），单遍、无外部基因组、无两遍统计**。全文件（基因组级稀疏覆盖）下每位点读少、参考收益小，优势回归列 codec。

### 7.4 修正后的 BAM 差距归因

差距**主要在 mapped 读编码**：genozip REF_INTERNAL 把 mapped 压到 ~0.11 b/bp（参考位置+失配），grz（self-ref 前）存全序列 ~0.32 b/bp。unmapped 两家都普通 LZMA（~1.1 b/bp），**无差距**。acgt codec 平庸（xz 可复现），**编码器不是杠杆**；杠杆是 mapped 读的参考式编码。rep.bam 上 genozip 显式 +GRCh38 反而变差（5.65→6.30 MiB），grz ART（6.64）也不及 genozip 内建（5.65）——**内建（数据自建）参考 > 外部基因组参考**。

### 7.5 self-ref 落地（grz 复现 REF_INTERNAL，2026-12-11）

逐 VBlock first-read 模板库（`SEQ_TMPL`，ASCII 列式、首现序）+ per-record 差分（`SEQ`：SR_LIT/SR_MATCH/SR_DELTA）+ 扁平流（`SEQ_PACKED`：unmapped + 长度不符）。**默认、无 flag、无外部基因组**（解压 `bam_reconstruct` 按 SEQ_TMPL 自动识别）。rep.bam：总 −5.4%（7,740,855→7,323,219）、序列 −14.5%；稀疏合成（1.00 reads/pos）−5.6%——**重复率全区间赢**，机制 = ASCII 模板 + LZMA 跨模板重叠 ≈ 隐式压实（对重复率不敏感）。verify 无损 + 149 单测。剩余序列差距（vs genozip 序列当量 ~1.96MB）：mapped 侧 817,556 vs SEC_REFERENCE+SQBITMAP 478,740（+70.8%，→ SQBITMAP 式差分 + 模板压实）；unmapped 侧 1,655,096 vs NONREF 1,483,217（+11.6%，genozip 用 ASCII+xz9）。

### 7.6 经验教训（方法论）

1. **数字对不上，先疑口径再疑机制**（0.26 vs 1.116 差 4.3×，最终是分母错了）。
2. **先验证输入假设，再建模**（"NONREF 装什么""mapped 比例"一条 `flagstat` 就能戳破）。
3. **源码 + 产物 > 拆二进制**（答案来自 genozip 源码 + header dump + samtools，全程没碰二进制）。
4. **决定性复现是收口关键**（unmapped ASCII + xz9 = NONREF，差 0.2%，一锤定音）。
5. **假设可证伪、及时止损，但先验靶子**（证伪了 6 个假设，但靶子立错了）。

## 8. 诚实判定（逐指标，"不落后 genozip"）

| 指标 | 现状 | 能否"不落后" | 依据 |
|---|---|---|---|
| **内存（大文件）** | grz 领先 ~12×（9GB vs 106GB）| **已达成** | 流式 VBlock |
| **内存（小文件）** | grz 偏高 1.8–2.4×（mouse/orf）| 可追（取舍）| 降线程/VBlock 可调 |
| **压缩率 BAM** | 落后 −18.8%（self-ref 后）| 难，需专用建模 | genozip 参考预测+专用 codec |
| **压缩率 VCF** | 落后 −21.7% | 难，需字典层 | genozip B250（§7.3 同源）|
| **压缩率 FASTQ** | mouse 即最优、orf 落后 −8.2% | 部分可追 | — |
| **压缩速度** | 慢 1.2–5.6×（全文件 ~93×，含 ART 旧缺陷）| 可追（工程）| 全候选评估是主成本 |
| **解压速度** | 慢 1.8× | 待定位 | 需 perf |
| **随机访问** | genozip slice 更细 | 功能差距，非比率 | VBlock 粗粒度 |

**诚实结论**："全面不落后 genozip"今天不成立。内存（大文件）已领先；压缩率是硬差距（需 genozip 级参考预测 + 逐段专用建模 + 字典层）；速度可追（工程）。**优势区**（守）：纯 Rust 自主可控、md5 审计链、流式低内存解压、wgs_aviti/atac_hiseq 对 GTZ 2.1–2.4×、BAM 对 CRAM −21.8%。

## 9. md5 完好性口径与勘误（2026-12-09，[源码]+[实证]）

genozip 容器默认存原文件累积 MD5 + per-VBlock digest，解压逐级校验（`digest.c`，粒度比 grz 细）；GTZ 有 `--verify`（实验性）。grz 差异仅 sidecar `.grz.md5` 信任锚分离 + 独立 `verify`。

| 工具 | FASTQ 文件级 md5 | BAM 文件级 md5 | BAM 记录流 md5 |
|---|---|---|---|
| genozip 15.0.11 | 不变 ✓ | 变（BGZF 重 framing）| 一致 ✓ |
| GTZ 3.0 | 不变 ✓ | 变 | 一致 ✓ |
| grz | 不变 ✓ | 变 | 一致 ✓ |

**结论**：BAM 文件级 md5 三家都保持不了（BGZF 重 framing 是普遍现象），**记录流一致性才是正确不变量**（bench BAM 完好性协议因此是记录流级）。`.fq.gz` 输入：三家默认都重压缩 .gz（文件 md5 变、内容无损）；**唯 grz `--keep-original-gz`（RAW 直通）保持文件级 md5 同一**（genozip 无此能力，`--bgzf=exact` 对 plain gzip 无效）。代价：RAW 1.22x vs 列式 24.1x（+131%）。**方法论教训**：完好性结论必须以"删原文件 → 解压 → cmp"干净闭环为准（此前三次因"静默失败 + 比对错误文件"得出假阳性）。

## 10. G2 转码实验（路线否决，2026-12-09）

deflate 解析→中间表示→逐位重建在真实数据上字节级成立（PoC `57bcb0a`）。但序列化+压缩实验（atac_hiseq，2.07M token，match 94.2%）：朴素 token 流最优压缩 3.05 MB（1.38x）、六列列式 3.88 MB（反而更差）、对照 bzip2 直接压 deflate 流 3.45 MB、**genozip 1.67 MB（低于 token 地板 45%）**。信息论墙：距离/长度 extra bits 近随机，通用压缩器无法移动 → genozip 必对 token 流做上下文模型级建模（DMC/PPM 类）。**裁定**："既字节同一又高比率"无现实路径（token 转码只到 1.38x；genozip 对普通 .gz 亦不保持文件级同一）——G2 搁置，主力转向 BAM 列 codec。

## 11. libbsc 上下文混合接入（2026-12-10，`5d9387f`）

QUAL/TAGS 高熵列改用 **libbsc**（Apache-2.0，BWT+QLFC 上下文混合；vendored `bsc/`，可移植基线构建）替代 bzip2/lzma。纯 Rust CM 候选均不合格（bmrc 慢 ~35× 且 GPL、augur 0.1 MB/s、DataCortex 只打 JSON）。**门控**：仅 QUAL/TAGS 段（BAM 62/63、FASTQ 5、SAM 41/42）；SEQ/READ_NAME 走 LZMA。**干净 A/B**：BAM rn_sample −4.53%、mouse_rnaseq −4.75%（QUAL 段 −18.3%；mouse 上 grz 8.45→8.05 MiB，**反超 genozip ~1.3%**）。无损 + 向后兼容（新 grz 解旧 .grz）。**约束**：含 Bsc 段（compressor id=7）的 .grz 需启用 libbsc 的构建解压。速度：libbsc 单线程 ~26 MB/s 压 / ~30 MB/s 解（未启用 OpenMP），并行靠 rayon 跨 VBlock。**处置决策**（GRZ_TASK_PLAN §0）：收敛为可选后端（`CompressorBackend` trait + feature gate），非性能核心、垫底做。

## 12. 随机访问与磁盘 I/O

- **随机访问**：grz 按 VBlock（粗粒度）vs genozip 按 slice（细粒度，官方特性）——功能差距，非比率差距。slice 局部解压性能对比 [缺失]。
- **参考缓存**：grz 索引无磁盘缓存（每次重建；mm10 38s、人基因组 ~50s，已有 `~/.cache/grz/` 二次 ~4s）vs genozip `.ref.genozip`、GTZ `.rbin2` 磁盘缓存——grz 参考模式 UX 落后。

## 13. 数据缺失清单（不编造）

| 缺失项 | 获取方法 | 优先级 |
|---|---|---|
| bit-per-base（grz/genozip 各数据集）| `压缩字节×8 / 总碱基数`（samtools view / FASTQ 行数×读长）| 中 |
| 单线程 vs 多线程吞吐 | `BENCH_THREADS=1/2/4/8/16/32 cross_eval.sh` | 高（速度 P0）|
| genozip slice 局部解压性能 | genozip 按 slice 取段 vs grz 按 VBlock，计时 | 中 |
| 序列建模最优 order-k | 消融（DnaCtx order-2 已落地，更高阶待测）| 中 |
| 标准数据集（1000G/GIAB/GRCh38）横评 | 下载 GIAB/1000G，同 cross_eval 跑 | 高（对标 [R2]）|
| VCF grz 全段 instrumentation | `grz info` 全段聚合（B250 归因坐实）| 高（VCF P1.5）|

## 14. 参考文献（均经检索核实）

| # | 来源 | 标识 |
|---|---|---|
| R1 | Lan D, et al. Genozip: a universal extensible genomic data compressor. *Bioinformatics* 2021;37(16):2225 | DOI 10.1093/bioinformatics/btab102；PMID 33585897 |
| R2 | Betschart RO, et al. A benchmark study of compression software for human short-read sequence data. *Sci Rep* 2025;15 | DOI 10.1038/s41598-025-00491-8 |
| R3 | Bonfield JK, et al. CRAM 3.1. *Bioinformatics* 2022 | DOI 10.1093/bioinformatics/btac010 |
| R4 | Fritz MHY, et al. Reference-based compression of HTS DNA. *Genome Res* 2011;21:734-740 | CRAM 原始论文 |
| R5 | Lan D, et al. genozip: fast compression for VCF. 2020 | PMID 32407471 |
| R6 | Lan D, et al. Deep FASTQ and BAM co-compression in Genozip 15. 2023 | ResearchGate 372195570 |
| R7 | Nazari F, et al. GeneSqueeze: lossless reference-free FASTQ. *Sci Rep* 2025 | DOI 10.1038/s41598-024-79258-6 |
| R8 | NanoSpring: reference-free nanopore compression | PMID 36747011 |
| R9 | GA4GH CRAM 规范 + codecs | samtools.github.io/hts-specs |
| R10 | Genozip 官方基准 | genozip.com/benchmarks |
| R11 | 本仓库实测 | `scripts/bench/cross_eval_baseline.csv`；`results/runs/cross_*` |
| R12 | genozip 15.0.101 源码 | `genozip-official/genozip/src/`（sam_seq.c / codec_acgt.c / b250.c / digest.c）|

## 附：方法学与前提校正

- **genozip 论文出处**：Lan et al. 2021, *Bioinformatics*（DOI 10.1093/bioinformatics/btab102），**非 Nature Communications**。Nature 门户 *Sci Rep* 2025（Betschart，DOI 10.1038/s41598-025-00491-8）是**第三方独立基准**，非 genozip 官方论文。
- **[实测]** 给来源 + 条件（硬件/软件/数据集/线程）；**[文献]** 给 DOI/PMID，仅引检索可核实内容；**[推断]** 显式标注 + 验证方式，不给伪精确百分比；**[缺失]** 附获取方法。
- **计时/内存口径**：hyperfine 32t、runs=3+warmup、热缓存；绝对值跨机器不可比（只比同机同法）。genozip 输出对线程数微敏（orf 5.76→5.61 MiB @32t，−2.6%）；grz/gtz 确定。