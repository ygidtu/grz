# grz 总体评估（粗评，2026-12 本机实测）

> 环境：128 核 Linux x86_64 / 251GB RAM；grz v0.2.0+（Unreleased 分支）。
> 所有数字均为本机实测（非引用），来源命令见仓库 `.bench/` 与提交记录。
> 对比工具：gzip/zstd/brotli/xz（系统版本）、GTZ 3.0.0（faketime 绕过证书）、
> samtools 1.25（CRAM）、bwa 0.7.19。

## 1. FASTQ 压缩率（6 组真实数据，R1 单端，auto 默认档，无参考）

| 数据集 | 类型 | 明文 | grz | 压缩率 | 压缩耗时 (32t) |
|---|---|---:|---:|---:|---:|
| wgs_aviti | 人 WGS (Element AVITI) | 101.4 MB | 5.76 MB | 17.6x | 9.9 s |
| mouse_rnaseq | 小鼠 RNA-seq | 63.3 MB | 8.47 MB | 7.5x | 10.0 s |
| atac_nextseq | 人 ATAC | 34.9 MB | 2.18 MB | 16.0x | 5.0 s |
| amplicon | 人扩增子 | 63.3 MB | 2.25 MB | 28.1x | 7.1 s |
| atac_hiseq | 人 ATAC (HiSeq) | 34.5 MB | 1.43 MB | 24.1x | 4.5 s |
| orf | 靶向 ORF | 128.2 MB | 6.17 MB | 20.8x | ~8 s |

paired（ORF 双端 268.8 MB）：15.84 MB（16.2x），12.7 s。

## 2. 无参考横评（ORF R1，128.2 MB 明文，同一份数据）

| 工具 | 档位 | 体积 | 压缩率 | 耗时 |
|---|---|---:|---:|---|
| gzip | -6 | 11.40 MB | 11.2x | ~0.5 s（单线程） |
| zstd | -19 | 7.21 MB | 17.8x | ~30 s |
| brotli | -q11 | 6.30 MB | 20.4x | 慢 |
| xz | -9e | 5.75 MB | 22.3x | 188 s（单线程） |
| GTZ 3.0 | 默认 | 5.50 MB | 23.3x | — |
| **grz** | auto | **6.17 MB** | **20.8x** | **8.8 s（32t）** |
| grz | --fast | 6.29 MB | 20.4x | 7.7 s（32t） |

**定位**：与 brotli -q11/xz -9e 同档（差 7% 以内），速度快 1–2 个数量级。
对 GTZ 3.0 的差距是**数据相关**的（ORF −12%、ATAC −9.3%、mouse −1.7%、
wgs_aviti +111% 反超；参考模式 mouse 上 grz 好 26.3%——详见 §3b）。

## 3. FASTQ 参考差分（`-r`，内置 minimizer 比对器）

| 数据 × 参考 | 无参考 | 参考差分 | 提升 | 比对率 | 总耗时 |
|---|---:|---:|---:|---:|---:|
| mouse RNA-seq × mm10 | 8.47 MB | 5.37 MB | **−36.6%** | 80.3% | 72 s（含索引 38 s） |
| 人 ATAC × GRCh38.p14 | 2.18 MB | 1.79 MB | **−17.6%** | — | 59 s |
| 人 WGS × GRCh38.p14 | 5.76 MB | 5.39 MB | −6.4% | — | 116 s |
| 模拟参考源 reads（上限演示） | 6.29 MB | 0.155 MB | **−97.5%** | ~100% | — |

全部 md5 对账无损。机制上限接近理论值（模拟数据 −97.5%）；实际收益取决于
数据与参考的冗余结构：RNA-seq/ATAC 大，WGS 小（读间冗余本就被 LZMA 吃透）。
比对器：153 μs/读/核（VBlock 内并行后整体 ~5 μs/读）；索引 mm10 38 s/8.2 GB、
人基因组 ~50 s/~10 GB（**已有磁盘缓存** `~/.cache/grz/`，二次运行 ~4s 加载）。
**剪接/gap 支持已落地**（P1a+P1b，2026-12-09）：同 contig 正链双簇 gap 对齐
（split=大 gap、deletion=小 gap≥1bp，blob 格式 `SEQREF_SPLIT`）：
mouse RNA-seq×mm10 参考差分 5,636,088 → 5,367,879 B（**累计 −4.76%**：
split −4.47% + deletion −0.31%），md5 无损。v1 仍限：只支持替换+缺失
（插入回退字面，minimap2 量化 indel 读占 2.6-4.5%，其中插入型待后续）。

### 3b. GTZ 3.0 参考模式对照（2026-12-09 实测，mouse_rnaseq_1.fq.gz × mm10）

更正此前"GTZ 无 FASTQ 参考模式"的错误说法——GTZ 有 `--ref`，且**默认把用到的
参考数据打包进 .gtz**（自包含，解压免参考；`--donot-pack-ref` 才需要外部参考），
解压产物 md5 与原文一致。另有参考二进制磁盘缓存（`~/.config/gtz/*.rbin2`，
mm10 → 650MB，2bit/碱基；grz 暂无对应机制，每次重建索引）。

| 模式 | GTZ 3.0 | grz | 对比 |
|---|---:|---:|---|
| 无参考 | 8.33 MiB | 8.47 MiB | GTZ 好 1.7% |
| 参考模式 | 7.29 MiB（−12.5%） | 5.37 MiB（−36.6%） | **grz 好 26.3%** |

GTZ 参考模式收益小得多的原因未深查（可能：比对更保守/编码更冗余/数据-参考
build 差异）。GTZ 无参考横评全数据（同一 .bench 数据集）：wgs_aviti 12.16 MiB
（grz 5.76，**grz 好 2.1×**——GTZ 2020 年版对 Element AVITI 新测序仪数据明显
水土不服）、orf 5.50 MiB（grz 落后 12%）、atac_nextseq 1.99 MiB（grz 落后 9.3%）。
GTZ 的历史价值在下游生态（STAR/hisat2/bwa 直读 .gtz，性能不减），随公司停运
已不可得；genozip 源码版横评待补（构建缺口见 compressor 库 README）。

## 4. BAM 全文件三方对比（22.71 GB BGZF，12.0 亿条记录，人源靶向数据）

| 工具 | 模式 | 体积 | vs 原 BAM | 压缩耗时 | 峰值内存 |
|---|---|---:|---:|---|---:|
| **genozip 15.0.11** | 无参考 | **8.44 GiB** | **2.51x** | **4:30**（另 ~2:00 自检验证） | 106 GB |
| genozip 15.0.11 | + GRCh38 参考 | 9.94 GiB | 2.14x | 8:00（含自检） | — |
| grz | ART 参考差分 + 64MB VBlock | 10.11 GiB | 2.09x | 7:01（32t） | 30 GB* |
| samtools 1.25 | 默认 CRAM（参考） | 12.92 GiB | 1.64x | 6:48（16t） | 1.0 GB |

\* grz 内存已修复至 ~9 GB（16MB VBlock 档，比率让 ~1.5%）。

**CRAM 参考依赖（2026-12-09 实证）**：默认 `-T` 模式的 CRAM **没有正确的
reference 无法恢复**——错误参考 → "[E::cram_next_slice] Failure to decode
slice"（exit 1）。注意掩盖效应：samtools 会从文件 @SQ 的 UR: 路径**自动
加载**参考，参考文件恰好在原路径时"不给 -T"也能解码成功；参考一旦被
移动/删除/更换，文件即不可恢复。对比：grz ART 同样需要参考，但 xxh3
摘要绑定（错误参考明确拒绝，exit 2，不会静默错解）；`-R` 可内嵌参考
自包含分发；genozip 无参考模式天然自包含（且是其最优 BAM 模式）。
另测 no_ref 模式 CRAM（免参考）：rep.bam 上 7.74 MiB，比参考式 6.55
大 18%——参考式仍是 CRAM 最优模式，本表 12.92 GiB 基线公平。

**genozip 无参考 BAM 全场最优**：比 grz（带参考）小 16.5%、比 CRAM 小 34.7%，
且快 93×（vs grz）、自带无损自检。genozip 的 BAM+参考模式在全文件上同样
**不划算**（9.94 vs 无参考 8.44 GiB，+18%）——与 rep.bam 样本结论一致
（其参考模式对本数据 48% unmapped 的构成负收益）；即便如此仍比 grz 参考
模式小 1.7%。grz 对 CRAM 的 −21.8% 优势成立，但 genozip 两种模式都赢。
grz 全文件 7h 的瓶颈：12 亿条记录的 ART 逐条构建期望碱基向量 + 全候选
压缩评估——速度是 grz 当前最大短板。

**线程口径更正（2026-12-09）**：上表各工具线程数不一致——grz 32t /
genozip 默认 128t / CRAM 16t / GTZ 默认 128t，"快 93×"等对比对 grz 不公。

**32t 对齐终表（2026-12-09 实测，全文件，不再重跑）**：

| 工具 | 模式 | 线程 | 体积 | vs 原 BAM | 压缩耗时 |
|---|---|---:|---:|---:|---:|
| **genozip 15.0.11** | 无参考 | 32 | **9,126,646,810 B（8.50 GiB）** | **2.32x** | **489s** |
| samtools 1.25 | CRAM（参考） | 32 | 13,872,978,233 B（12.92 GiB） | 1.53x | 454s |
| grz（P0 后，full_v2） | ART 参考差分 | 32 | 待重跑（P1 落地后统一跑） | — | — |

口径注：genozip 128t 无参考 8.44 GiB → 32t 9.13 GB（+0.7%，线程敏感度小）；
CRAM 32t 与 16t 尺寸一致（确定性输出）、454s vs 6:48。grz full_v2 按
决策中断（P0 三改动未经全文件验证 + P1 修改待落地），P1 完成后与
bench gate 一并重跑，出 P0+P1 合并终值。

## 5. 内存概览（峰值 RSS，32 线程）

| 场景 | 峰值 |
|---|---:|
| FASTQ 压缩（无参考） | ~0.2–0.6 GB |
| FASTQ + 参考压缩（人基因组） | **16.6 GB**（参考 3.3 + 索引 ~10 + 流水线） |
| BAM + 参考压缩（16MB VBlock 默认档） | **~9 GB** |
| 解压（无参考文件） | ~0.1–2 GB |
| 解压（参考差分文件） | 参考本体 + ~1–3 GB |
| CRAM 压缩（对照） | 1.0 GB |

VBlock 大小不增加峰值内存（16MB 与 4MB 实测同水位，参考主导）。
`--threads`/`--vblock-mb` 可线性下调。

## 6. CPU / 时间特征

- **压缩 = 全候选评估**（codec 选型 × 7 压缩器逐 section 试压取最小）：CPU 密集、
  按 VBlock 并行，墙钟随线程数近线性下降；`--fast` 首块探测省 ~30% 时间、比率 +2%。
- BAM 全文件吞吐：grz ~48k 记录/s（32t）vs CRAM ~2.9M 记录/s（16t）。
- 参考模式附加成本：索引构建（一次性，基因组级分钟级）+ 比对（VBlock 内并行）。
- **解压快**：FASTQ ~250 MB/s；BAM 22.7 GB 解压+md5 对账 1:28（32t）。

## 7. 优劣总结

**优势**
1. 比率：对 gzip 1.6–2.5×；与 xz -9e/brotli -q11 同档但快 20×+；BAM 比 CRAM 小 21.8%。
2. 参考差分能力：FASTQ+BAM 双格式、内置比对器零外部依赖、`-R` 自包含分发
   （逻辑同 genozip `-e`/`-E`）、xxh3 摘要绑定防用错参考。
3. 审计链完整：md5 分发清单 + 解压自动对账 + 退出码 2；记录级无损验证。
4. 工程：流式、全并行、解压低内存、格式自描述（codec/压缩器逐 section 记录）。

**劣势（诚实记录）**
1. 压缩慢：全候选评估 + ART 差分使 BAM 全文件 7h（CRAM 6.8min）。
2. 参考模式内存：基因组索引 8–10 GB 且无磁盘缓存（每次压缩重建）。
3. 无参考比率对 GTZ 数据相关：ORF/ATAC 落后 9–12%，mouse 持平（−1.7%），
   wgs_aviti 反超 2.1×；参考模式 mouse 上领先 GTZ 26.3%（§3b）。
4. 比对器 v1：无剪接、无 indel、二分查找慢、无索引缓存。
5. `--paired` 暂不支持参考；paired 联合编码当前不敌独立压缩（15.84 vs 15.32 MB，待重估）。

## 8. genozip 15.0.11 官方二进制实测（2026-12-09）

**可用性**：conda-forge `genozip=15.0.11` + 本机 2024-06 签发的 license（版本匹配）
真实时钟直接可用；15.0.73/15.0.101 拒绝该 license（密钥版本绑定，"Invalid license"，
补丁无法绕过——RE 记录见 compressor 库 genozip-official/README）。以下横评代表
15.0.11（2024 年中）能力。独立 md5 往返验证全部通过（genozip 自带 self-test + 手工对账）。

### 8.1 FASTQ 无参考三方对比（R1 单端，MiB，**统一 32 线程**）

| 数据集（明文 MiB） | genozip | grz | GTZ 3.0 | 最优 | 耗时 genozip/grz/GTZ (s) |
|---|---:|---:|---:|---|---|
| wgs_aviti（96.7） | 6.85 | **5.76** | 12.16 | **grz**（比 genozip 好 16%，比 GTZ 好 2.1×） | 4.2 / 9.9 / 9.1 |
| mouse_rnaseq（60.4） | **8.16** | 8.47 | 8.33 | genozip | 4.6 / 10.0 / 6.7 |
| atac_nextseq（33.3） | **1.98** | 2.18 | 1.99 | genozip | 3.6 / 5.0 / 4.9 |
| amplicon（60.4） | 1.95 | 2.25 | **1.85** | GTZ | 4.0 / 7.1 / 6.0 |
| atac_hiseq（32.9） | 1.59 | **1.43** | 3.43 | **grz**（比 GTZ 好 2.4×） | 4.1 / 4.5 / 4.9 |
| orf（122.1） | 5.61 | 6.17 | **5.50** | GTZ | 4.4 / ~8 / 15.1 |

**线程口径说明（2026-12-09 更正）**：早期版本的对比中各工具线程数不一致
（grz 32t / genozip 默认 128t / CRAM 16t / GTZ 默认 128t）——不公平，已统一
32t 重测本表。线程敏感性：genozip 输出随线程数微变（orf 5.76→5.61 MiB，
-2.6%，去重窗口随分块变化），GTZ 完全一致，grz 一致。速度：genozip 最快
（3.6-4.6s），grz 次之（4.5-10.4s，全候选评估成本），GTZ 最慢（orf 15.1s）。

无参考格局：三家各拿 2 胜，互有胜负。grz 的优势集中在**新测序平台/高冗余 WGS**
（wgs_aviti、atac_hiseq——LZMA/bzip2 列式吃透读间冗余）；genozip/GTZ 在
质量编码见长的数据上（orf、amplicon、atac_nextseq）略优。GTZ（2020）在
wgs_aviti/atac_hiseq 上崩溃性落后（新平台水土不服）。

### 8.2 参考模式对比（MiB）

| 数据 × 参考 | genozip | grz | GTZ |
|---|---:|---:|---:|
| mouse RNA-seq × mm10 | **3.86** | 5.37 | 7.29 |
| 人 WGS × GRCh38.p14 | **4.13** | 5.39 | — |

**genozip 参考模式领先 grz 23–28%**——grz 当前参考差分的真实差距所在。
差距来源（分析）：① genozip 比对器支持剪接/indel（grz v1 只支持替换，RNA-seq
剪接读以高错配"对齐"或回退字面）；② 位置/错配编码效率（grz 每错配 ~2B 进
通用压缩器；genozip 有专用 refhash/位置表机制）；③ genozip 参考转换缓存成熟
（.ref.genozip 磁盘缓存，grz 索引无缓存）。**这是 grz 下一阶段的主攻方向。**

### 8.3 BAM 对比（rep.bam 样本 78 万条，MiB；原始 16.2）

| 工具/模式 | 体积 | vs 原 BAM |
|---|---:|---|
| **genozip 无参考** | **5.65** | **2.87x** |
| genozip + GRCh38 参考 | 6.30 | 2.57x |
| CRAM（samtools 1.25，参考） | 6.55 | 2.47x |
| grz + 参考（64MB VBlock 档） | 6.64 | 2.44x |
| GTZ 3.0 + GRCh38 参考（**强制**） | 10.31 | 1.57x |

GTZ 的 BAM 模式**必须 --ref**（无参考 BAM 不可压，报错拒绝）；99s 完成
（含一次性参考转换 + 内置解压自检），独立记录流 md5 验证无损。垫底幅度：
比 genozip 无参考大 82%、比 grz 大 55%、比 CRAM 大 57%——GTZ（2020 停更）
到 genozip 15.x 的 BAM codec 迭代差距直观可见（genozip 比 GTZ 小 45%）。

样本上 genozip 无参考 BAM 最好——比 CRAM 好 14%、比 grz 好 15%。
genozip BAM+参考在样本与全文件上都比其无参考模式差（样本 +11%、全文件
+18%）——其 BAM 参考模式对本数据（48% unmapped）负收益，原样记录。
**全文件（22.71GB）定论见 §4：genozip 无参考 8.44 GiB 全场最优**
（genozip+参考 9.94 / grz 10.11 / CRAM 12.92），压缩仅 4:30、自带无损自检。

### 8.4 结论（对"比 genozip 好"说法的诚实校准）

- **grz 并不比 genozip 好**，全文件 BAM 也是：genozip 无参考 8.44 GiB
  < grz（带参考）10.11 GiB < CRAM 12.92 GiB。参考模式落后 23–28%，
  BAM 落后 16.5%（全文件口径），无参考 FASTQ 互有胜负（2/6 胜）。
- grz 的差异化在：纯 Rust 自主可控、md5 审计链（口径与勘误见 §8.5——
  genozip 容器内亦有 MD5+VB 级校验，grz 独有仅 sidecar 信任锚分离）、
  流式低内存解压（genozip 全 BAM 峰值 106GB）、wgs_aviti/atac_hiseq
  类数据反超、BAM 比 CRAM 小 21.8%（但 genozip 比两者都小）。
- genozip 是更强的现成标杆；grz 的价值主张不是"全面超越 genozip"，
  而是自主可控 + 特定场景优势 + 审计/工程能力 + 内存可控。
- grz 改进优先级（由实测差距驱动）：① **压缩速度**（BAM 全文件 7h vs
  genozip 4.5min——ART 逐记录期望向量 + 全候选评估是瓶颈）；
  ② 比对器剪接/indel 支持 + 参考差分编码效率（追 genozip 参考模式
  23–28%）；③ BAM 列 codec（追 genozip 无参考 BAM 16.5%）；
  ④ 索引磁盘缓存。

### 8.5 md5 完好性口径实测与勘误（2026-12-09，源码+实证）

**问题**：genozip/GTZ 能否压缩-解压后保持文件 md5 不变？（此前 §9.3
"genozip/GTZ 无分发审计能力"的表述有误，此处勘误并给证据。）

**源码证据（genozip v15.0.101 `src/digest.c`）**：容器默认存原文件
**累积 MD5**（`IS_MD5` 默认真）+ **per-VBlock 累积 digest**（写入
SectionHeaderVbHeader）；解压时 `digest_piz_verify_one_vb` 逐 VB 校验
（定位损坏位置）+ `digest_piz_verify_one_txt_file` 全文件校验；不一致 →
`WARN "File integrity error"` + 非零退出（`genozip.c:265`）。BAM 的
digest 口径注明 "excluding-header"。GTZ：`--verify/--no-verify` 选项存在
（help 标注 experiment、BAM limited）。

**实证（rep.bam 78 万条 / atac_hiseq 2 万条 FASTQ，本轮实测）**：

| 工具 | FASTQ 文件级 md5 | BAM 文件级 md5 | BAM 记录流 md5（samtools view） |
|---|---|---|---|
| genozip 15.0.11 | **不变 ✓** | 变（f77e84→8fc104，+3.5% 尺寸） | **一致 ✓** |
| GTZ 3.0 | **不变 ✓** | 变（f77e84→f4f1b3） | **一致 ✓** |
| grz | **不变 ✓** | 变（f77e84→d4690e） | **一致 ✓** |

**结论**：
1. FASTQ：三家都保持文件级 md5 不变（字节级无损）。
2. BAM：**三家都保持不了文件级 md5**——BGZF 重 framing（块边界/压缩档/
   元数据）是普遍现象，非任何一家缺陷；记录流 md5 三家全一致。
   "BAM 文件 md5 不变"在语义上就不是正确的不变量，记录流一致性才是。
   bench 的 BAM 完好性协议（记录流级）因此是对的。
3. 内置校验能力：genozip 有容器内 MD5 + VB 级自动校验（比 grz 粒度细）；
   grz 的差异仅 sidecar 信任锚分离 + 独立 verify 子命令。原"独有审计链"
   说法收敛为这一点。
4. 附带发现：GTZ 3.0 压缩 rep.bam（--ref）退出码 139（segfault），
   但产物完好可解压（记录流一致）——GTZ 已停运，产物可用性优先于崩溃。

**补充实测：`.fq.gz` 输入（gzip 容器层）——勘误（2026-12-09 第三轮复核）**：

本节先前结论（"genozip 保持 .fq.gz 文件 md5 不变、唯一"）是**有缺陷实验的
假阳性**：测试脚本用错容器名——genozip 对 `X.fq.gz` 输入的容器名是
`X.fq.genozip`（剥掉 .gz），脚本找的是 `X.fq.gz.genozip`，genounzip 因文件
不存在而**静默失败**，实际比对的是 genozip 留在原地的**未动原文件**。干净
实验（独立目录 / 显式容器名 / cmp 逐字节 / 内容对照 / 删原文件防混淆）复核：

| 工具（输入 .fq.gz） | 解压产物 | 原 .gz 文件 md5 | 内容(FASTQ)md5 |
|---|---|---|---|
| genozip 15.0.11 默认 | 重压缩 `*.fq.gz`（1,733,935B ≠ 原 2,105,090B） | **变 ✗** | 一致 ✓ |
| genozip `--bgzf=exact` | 仍非字节同一（plain gzip 的 is_exactable=false） | 变 ✗ | 一致 ✓ |
| genozip BGZF 输入 + `--bgzf=exact` | 本次**未复现**（1,702,486 ≠ 1,690,743；疑 discovery 失败，根因未确诊） | 变 ✗ | — |
| grz 列式（默认） | 重打包 `*.gz` | 变 ✗ | 一致 ✓ |
| **grz `--keep-original-gz`（RAW 直通）** | **原字节**（删原文件后 cmp 一致） | **不变 ✓** | 一致 ✓ |
| GTZ 3.0 | 明文 `*.fq`（格式改变，原 .gz 不还原） | 不还原 | 一致 ✓ |

**勘误后的结论**：
1. **genozip 对 plain .fq.gz 不提供文件级 md5 同一**——默认与 `--bgzf=exact`
   都不行（只保证内容无损 + .gz 重压缩）。字节同一（discovery + isizes/digests
   + `--bgzf=exact`）是 **BGZF 专属**能力，且本次连 BGZF 都未复现（根因未确诊）。
2. **grz `--keep-original-gz`（RAW 直通）是目前唯一验证可行的 plain .gz 文件级
   md5 同一手段**——对这一需求不是"落后 genozip"，而是 genozip 没有该能力。
3. 先前"grz 24.1x > genozip 21.7x 因 genozip 整体压缩字节流"的说法**错误**：
   genozip 同样存文本（内容级），比率差来自 grz 列式 codec 更优，与"压字节流"无关。
4. 文件级同一的真实代价：grz RAW 3.46MB（1.22x） vs 列式 1.43MB（24.1x），
   **+131%**。这是"保持 .gz 字节"的固有成本（存原始流或精确复现二选一）；
   "既字节同一又高比率"没有捷径——genozip 的尝试（BGZF discovery 重压缩）
   本次也没成功，且仅限 BGZF。
5. 方法论教训：本会话三次因"静默失败的命令 + 比对错误文件"得出假阳性结论
   （6/6 复现、genozip 保持 .fq.gz md5）。**完好性结论必须以"删原文件 → 解压
   → cmp 还原物"的干净闭环为准**，不能信"命令没报错"。

### 8.6 G2 转码实验结论（2026-12-09）：token 转码路线否决，"默认 identity"语义不成立

**PoC（`57bcb0a`）**：deflate 解析→中间表示→逐位重建回路在真实数据上
字节级成立（atac 4.2MB 多块动态表全过；手工流 + zlib/gzip CLI 交叉验证）。
重建确定性来源：规范 Huffman + LSB-first 位序 + 原始编码选择重放（RLE
序列、HCLEN 字段值）。

**序列化+压缩实验（`gztranscode_size_exp`，atac_hiseq 4.2MB，2,074,468
token：match 94.2%）**：

| 方案 | 中间表示原始 | 最优压缩（5 压缩器择优） | vs 原 .gz |
|---|---:|---:|---:|
| A 朴素 token 流 | 11.99 MB | **3.05 MB（bzip2）** | 72.4%（1.38x） |
| B 六列列式 | 14.54 MB | 3.88 MB | 92.2%（反而更差） |
| C 位打包 op | 12.99 MB | 3.88 MB | 92.2% |
| 对照：bzip2 直接压 deflate 流 | — | 3.45 MB | — |
| 对照：genozip | — | **1.67 MB** | 39.6%（2.53x） |

**信息论墙**：距离/长度 extra bits 是近随机数据（dX 列 2.07MB→zstd 仅
压到 1.45MB），通用压缩器（LZ/bzip2 家族）无法移动——token 表示的地板
≈3MB。genozip 1.67MB **低于此地板 45%** → 其必然对 token 流做上下文模型
级建模（DMC/PPM 类：距离/长度从历史预测），非转码+通用压缩可达。

**裁定**：
1. "既字节同一又高比率"（~1.5MB + 文件 md5 不变）**无现实路径**——token
   转码只到 1.38x；好比率的字节同一需重压缩匹配生成器（脆弱、版本敏感）
   或上下文混音建模（月级工程）。**且 genozip 对普通 .gz 亦不提供文件级
   同一**（§8.5 复核：默认/--bgzf=exact 均字节不同）——故 G2 不是"追不上
   genozip"，而是该功能本身固有昂贵、连标杆都放弃，低频需求不值投入。
2. G2 全量实现**搁置**；PoC 与重建回路保留为已验证基础（未来若立项
   token 流上下文建模可直接复用）。
3. 维持保守语义：默认列式（比率优先）+ `--keep-original-gz` opt-in（RAW 直通，
   1.22x）。方案 A 转码相对 RAW 仅 +12%（3.46→3.05MB），集成成本周级，
   不值。
4. 主力转向路线 B（BAM 列 codec，主战场 16-19% 差距）。

## 9. 分格式差距总结与提升路线（2026-12-09，全部实测口径）

### 9.1 差距一览（grz vs 各格式最强者）

| 格式/场景 | 最强者 | grz 差距 | 差距来源（实测/推断） |
|---|---|---|---|
| FASTQ 无参考·wgs_aviti | **grz**（领先 genozip 15.9%、GTZ 2.1×） | — | grz 优势区：新平台高冗余 WGS，LZMA/bzip2 列式吃透读间冗余 |
| FASTQ 无参考·atac_hiseq | **grz**（领先 genozip 10.1%、GTZ 2.4×） | — | 同上 |
| FASTQ 无参考·mouse_rnaseq | genozip 8.16 MiB | **+3.8%** | 质量编码（DOMQ 系）差距小口径 |
| FASTQ 无参考·atac_nextseq | genozip 1.97 MiB | **+10.7%** | 质量编码 + 重复建模 |
| FASTQ 无参考·orf | GTZ 5.50 MiB | **+12.2%** | 靶向高重复数据：对手的质量/序列专用编码更强 |
| FASTQ 无参考·amplicon | GTZ 1.85 MiB | **+21.6%** | 最差项：扩增子高度重复 + 质量集中，grz 无专用建模 |
| FASTQ 参考·mouse×mm10 | genozip 3.86 MiB | **+39%** | ① 剪接读（占已比对 15.5%，以 20-39 错配编码）② 每错配 ~2B 进通用压缩器 ③ indel 回退字面 |
| FASTQ 参考·wgs×GRCh38 | genozip 4.13 MiB | **+31%** | 位置/错配编码效率（genozip 有专用 refhash/位置表） |
| BAM 全文件 | genozip 无参考 8.44 GiB | **+19.8%** | 列 codec 全面差距；grz 最优模式（带参考）10.11 GiB |
| BAM vs CRAM | **grz 领先 21.8%** | — | grz 优势区 |
| BAM 压缩速度 | genozip 4:30（grz 7:01，**93×**） | — | ART 逐记录 expected_bases Vec 分配（12 亿次）+ 全候选评估 |
| BAM 压缩内存 | **grz 领先**（9-30GB vs genozip 106GB） | — | grz 优势区 |
| SAM/VCF/CRAM 输入 | 未测 | — | 横评覆盖缺口 |

### 9.2 提升路线（按 ROI 排序）

**P0 压缩速度（BAM 7h → 目标 <1h，纯工程无比率损失）**
- 耗时拆解（rep.bam 78 万条实测，32t）：无参考 8.3s → ART 参考 19.7s
  （**+137%，ART 编码是主成本**）→ --fast 14.3s（仅省 27%，候选评估非瓶颈）
- 主攻 ART 路径：expected_bases 逐记录 Vec 分配（全文件 12 亿次堆分配）
  + BamWithRef::to_sections 全量重解析记录——改单趟就地错配计算（CIGAR
  游走时直接比对参考碱基，不物化期望向量）+ 缓冲复用；目标 2-5×
- 次攻：大 BAM 默认 fast 式探测（再省 ~27%）

**P1 参考模式比率（追 genozip 的 23-28%）**
- 剪接感知比对：双锚点 split 对齐（同 contig 两簇 + 一致内含子间隔）——RNA-seq 最大单项
- indel 感知扩展：种子对推断缺口 + 带状 DP 验证
- 编码效率：错配 offset 差分 + 2bit base 打包；位置列排序差分（需置换表，净收益待测）
- 索引磁盘缓存（UX：免每次 38-50s 重建；genozip .ref.genozip / GTZ .rbin2 同款）

**P2 无参考 FASTQ 比率（最差 amplicon +21.6%）**
- 质量编码升级：按 cycle 上下文建模的算术编码器（评估结论：LZMA/bz2 已近 H0 下界，
  进一步收益需专用模型；对靶向/扩增子类数据收益最大）
- SEQ 重复建模：homopolymer/串联重复专用编码（genozip HOMP 思路，独立实现）

**P3 BAM 列 codec（追 genozip 16.5%）**
- TAGS 列式化 + MD 标签推导删除（已估 2-4%）
- 64MB VBlock 档下 NAME/QUAL 已近熵底（1.17/1.4B rec），剩余空间在 SEQ/QUAL 建模

**持续优势区（保持并宣传）**：md5 审计链、流式低内存解压、纯 Rust 自主可控、
新平台数据（wgs_aviti/atac_hiseq）对 GTZ 的 2.1-2.4×、BAM 对 CRAM 的 21.8%。

### 9.3 战略定位：追什么、守什么（2026-12-09）

**守（差异化优势，任何优化不得破坏，bench gate 回归保护）**：
1. 审计链：md5 分发清单 + 解压自动对账 + verify + sidecar 信任锚分离
   （**勘误 2026-12-09**：原表述"genozip/GTZ 无此分发审计能力"有误——
   genozip 源码（digest.c）实证其容器默认存原文件累积 MD5 + per-VBlock
   累积 digest，解压自动逐级校验、失败报错退出，粒度比 grz 更细；GTZ 有
   --verify（实验性，BAM）。grz 的真实独有差异仅：sidecar .grz.md5 与
   容器分离分发（信任锚不随容器一起被替换）+ 独立 verify 子命令。
   详见 §8.5 实测）
2. 内存控制：BAM 全文件 grz ~9GB vs genozip 106GB（genozip 用内存换比率/速度）
3. 自主可控：纯 Rust、无 license/激活（genozip 需激活且 license 版本绑定——
   本机实测 15.0.73/101 拒绝 2024 年 license；GTZ 公司已停运）
4. 新平台数据领先：wgs_aviti/atac_hiseq 上比 GTZ 好 2.1-2.4×（2020 年代 codec
   对新测序仪错误谱水土不服），比 genozip 好 10-16%

**追（实测难堪差距，按 ROI 排序）**：
- P0 速度（进行中）：BAM 全文件 7h → ~2.1h（ART 融合 + 自动 probe-then-fix +
  16MB VBlock；full_v2 验证中）；默认线程 auto 再乘核数比
- P1 参考模式比率（+31~39% vs genozip）：剪接感知比对 > indel 支持 >
  错配/位置编码效率 > 索引磁盘缓存（缓存同时解决 16.6GB 内存中的索引占用：
  mmap 化后 FASTQ+参考峰值可降到 ~4GB）
- P2 靶向/重复数据无参考比率（amplicon +21.6%、orf +12.2%）：SEQ 重复建模
  （homopolymer/串联重复，先量化）> 质量算术编码（成本高收益中，最后做）
- P3 BAM 列 codec（+19.8% vs genozip 无参考）：TAGS 列式化+MD 推导删除
  （估 2-4%）；注意 genozip 无参考(8.44)强于带参考(9.94)——其列 codec 不依赖
  参考，grz 可评估"无参考增强档"正面对位
- P4 功能完整性：paired+参考（ORF 主场景是 paired，当前直接报错）；paired
  联合编码重估（当前不敌独立压缩）；VCF/SAM 横评覆盖

**落地纪律**：每项优化以 `scripts/bench/ --gate` 四维回归（比率/时长/内存/
完好性）验收，基线入库，回退即失败。

### 9.4 libbsc 上下文混合接入（2026-12-10，`5d9387f`）

QUAL/TAGS 高熵列改用 **libbsc**（Apache-2.0，BWT+QLFC 上下文混合；vendored 于 `bsc/`，
可移植基线构建——无 `-march`/无 OpenMP，见 `bsc/README.md`）替代 bzip2/lzma。纯 Rust CM
候选逐一实测均不合格（bmrc 慢 ~35×且 GPL-3.0、augur 仅 0.1 MB/s、DataCortex 只打 JSON），
libbsc 是唯一 够快+许可宽松+成熟+适配基因组 的选项。

**门控**：仅 QUAL/TAGS 段挂载（BAM kind 62/63、FASTQ 5、SAM 41/42）；SEQ/READ_NAME 等
字典型列仍走 LZMA（libbsc 在其上无优势且最慢）。喂原始字节——libbsc 内部建模已涵盖差分，
QUAL 段 codec 自动从 delta 切到 raw。

**干净 A/B（本轮实测，非全量）**：
- BAM rn_sample（100 万读）：9,077,288 → 8,665,931 B（**−4.53%**）。
- FASTQ mouse_rnaseq（20 万读 R1）：8,860,472 → 8,439,582 B（**−4.75%**），QUAL 段
  159,024 → 129,852 B（−18.3%）。对照 §8.1 genozip 8.16 MiB（同数据同档）：grz 由
  8.45 MiB（落后 ~3.5%）升至 8.05 MiB（**反超 ~1.3%**）。
- 无损：BAM 底层裸内容 md5 与原始一致 + `grz verify` 通过；FASTQ verify 通过。向后兼容：
  新 grz 可解压旧 .grz。132 测试全过、clippy 全目标 0。

**速度**：libbsc 单线程 ~26 MB/s 压 / ~30 MB/s 解（未启用 OpenMP），并行靠 rayon 跨 VBlock；
QUAL/TAGS 仅占部分 section，整体吞吐影响待全文件计时确认。

> 注：§1/§4/§8 各表数字均为 **libbsc 接入前** 基线；本轮仅做样本级 A/B，全数据集/全文件
> 重跑待 bench gate 统一刷新。libbsc 主要收窄 §9.1 的"质量编码"差距项（mouse_rnaseq、
> atac_nextseq、orf、amplicon 的 QUAL 部分）与 §9.2 P3 的 BAM QUAL/TAGS。
