# 基准测试流水线（验收级横评）

对 grz 与对照工具（genozip / GTZ / samtools CRAM）做**比率、时长、内存、
完好性**四维充分横评。本目录是代码验收的基础设施：任何改动跑
`./bench.sh --gate` 不回归才算过。

## 设计原则（方法论）

1. **线程对齐**：所有工具统一 `BENCH_THREADS`（默认 32）——历史教训：
   早期对比 grz 32t vs genozip 128t vs CRAM 16t，不公平。
2. **四维指标**（每个 工具×数据集×模式 单元）：
   - `ratio`   = 明文/压缩体积（CSV 记录原始字节，不用舍入值）
   - `wall_s`  = 压缩墙钟（/usr/bin/time -v，不含解压验证）
   - `rss_mb`  = 压缩峰值 RSS（/usr/bin/time -v Maximum resident）
   - `integrity` = **解压还原逐字节/逐记录一致**（不通过 = 验收失败，
     无豁免；grz 另有 md5 清单自动对账 + `grz verify` 双保险）
3. **计时与验证分离**：压缩计时用各工具的最快模式（genozip `--no-test`、
   GTZ `--no-verify`），完好性用**独立的解压运行**验证——计时不被自检
   污染，验证不走过场。
4. **重复取优**：`BENCH_REPEATS`（默认 2）次重复，报最优值（机器状态
   噪声实测可达 ±30%，单次运行不可信）。
5. **确定性记录**：工具版本、线程数、数据集明文 md5、输出目录、时间戳
   全部落盘（results/<ts>/manifest.txt）。
6. **门禁模式**：`--gate` 对照 `results/baseline.csv`——比率回退 >
   `GATE_RATIO_PCT`（默认 0.5%）、时长回退 > `GATE_TIME_PCT`（默认
   15%）、内存回退 > `GATE_MEM_PCT`（默认 20%）、**任何完好性失败**
   → 退出码 1。

## 用法

```bash
./bench.sh --smoke            # 快速冒烟（1 个小 FASTQ + BAM 样本，验证管道）
./bench.sh --full             # 全矩阵（6 组 FASTQ × 无参考/参考 + BAM）
./bench.sh --gate             # 验收门禁（对照 baseline.csv）
./bench.sh --save-baseline    # 把本次结果存为门禁基线

# 环境变量（均有默认值，指向本机布局）
GRZ_BIN=... GENOZIP_BIN=... GTZ_BIN=... SAMTOOLS=...
REF_MM10=... REF_HG38=...          # 参考模式所需
BENCH_THREADS=32 BENCH_REPEATS=2
TOOLS=grz,genozip,gtz,cram         # 子集
DATASETS=wgs_aviti,orf             # 子集
MODES=fastq_noref,fastq_ref,bam    # 子集
```

## 数据集注册表（datasets/）

| 名称 | 文件 | 类型 | 明文 | 参考（ref 模式） |
|---|---|---|---|---|
| wgs_aviti | .bench/wgs_aviti_1.fq.gz | FASTQ | 101.4MB | GRCh38.p14 |
| mouse_rnaseq | .bench/mouse_rnaseq_1.fq.gz | FASTQ | 63.3MB | mm10 |
| atac_nextseq | .bench/atac_nextseq_1.fq.gz | FASTQ | 34.9MB | GRCh38.p14 |
| amplicon | .bench/amplicon_1.fq.gz | FASTQ | 63.3MB | —（无匹配参考，跳过 ref） |
| atac_hiseq | .bench/atac_hiseq_1.fq.gz | FASTQ | 34.5MB | GRCh38.p14 |
| orf | .bench/orf_1.fq.gz | FASTQ | 128.2MB | —（待用户提供 ORF 文库） |
| rep_bam | genozip-official/bench/rep.bam | BAM | 17.0MB | GRCh38.p14 |
| full_bam | ../SRX25620975.bam | BAM | 22.7GB | GRCh38.p14（--full-only，慎用） |
| vcf_1m | .bench/vcf_1m.vcf | VCF | 60.5MB | —（无参考模式） |

数据集文件从 `genozip-rs/.bench/` 符号链接/复制（路径见 datasets.conf）。

## --fair：正式公平对比（grz vs genozip）

双向计时 + 多轮中位数 + 交替执行，用于对外报告与阶段总结；门禁路径
（--gate/--save-baseline）行为不受影响。

- **档位对齐**：`default↔default`、`fast↔grz --fast / genozip --fast`、
  `best↔grz --max-ratio / genozip --best`——两工具都无数字档位，按语义配对；
- **测量**：`/usr/bin/time -v` → user/sys CPU + 峰值 RSS；wall 用 date 包裹；
  压缩与解压分别独立计时（解压输出口径：FASTQ/BAM 两工具各自还原
  gz/BGZF 对称，VCF 用 grz `-p` 对齐 genozip 的纯文本还原）；
- **轮次**：warm-up 1 轮（round=0，不入统计）+ 计时轮（default 5 轮、
  fast/best 3 轮，`BENCH_FAIR_ROUNDS`/`BENCH_FAIR_ROUNDS_ALT` 可调）；
  同一轮内两工具交替执行（奇数轮 grz 先、偶数轮反序），抵消负载漂移；
- **统计**：中位数 [min–max]；% 差异 = grz 相对 genozip（正 = 更慢/更耗
  内存/更大；比率行正 = grz 更好）；
- **完好性**：末轮产物解压后与原明文 md5 对账（FASTQ gunzip 归一、
  BAM 走 samtools view 记录流、VCF 直比）；
- **genozip 压缩带 `--no-test`**：计时与验证分离（grz 默认亦不解压自检）；
- **无硬性内存上限**：同机运行、实测峰值 RSS（硬上限会造成不对称的
  分配失败伪影，故不设限、只测量）。

```bash
./bench.sh --fair                                    # 全量：6 数据集 × 3 档位对
FAIR_DATASETS=mouse_rnaseq ./bench.sh --fair         # 子集
FAIR_MODES=default ./bench.sh --fair                 # 只跑默认档
```

输出 `results/runs/<ts>/`：`results_fair.csv`（每次运行原始行）、
`summary_fair.md`（汇总）、`manifest.txt`（环境/版本/数据集 md5/负载）、
`work/timings/`（逐运行 `/usr/bin/time -v` 日志）。

注：`vcf_1m` 为原 `bp_1m.vcf` 的等价替代（p1_NA12878_sub.vcf.gz 头部 +
前 100 万变异行，明文 60,470,190 B；原文件已随 /tmp 清理丢失）。

## 完好性验证协议（按工具）

- **FASTQ**：解压 → gunzip 归一 → md5 == 原明文 md5（逐字节）。
- **BAM**：`samtools view 还原.bam | md5sum` == `samtools view 原.bam | md5sum`
  （记录流级；BGZF 重 framing 字节可不同，记录必须一致）。
- **CRAM 特例**：CRAM 写入时规范化 tag 顺序（SAM 规范：顺序无语义，
  实测 `NM/MD/YT` 顺序重排）→ 完好性用"前 11 字段全等 + tag 集合全等"
  的归一化逐记录比对（rep.bam 78 万条 0 差异实测）。grz/genozip/GTZ
  保持记录流逐字节一致，用严格 md5 比对。
- **grz 附加**：解压时 md5 清单自动对账（内置，不符 exit 2）+ 可选
  `grz verify`（解码 + 摘要比对）。
- 任何工具完好性失败 → 该单元 `integrity=FAIL`，门禁直接不通过。

## 输出

```
results/<ts>/
├── manifest.txt        # 环境/版本/线程/数据集 md5
├── results.csv         # 每单元一行：tool,dataset,mode,threads,repeat,
│                       #   plain_bytes,comp_bytes,ratio,wall_s,rss_mb,integrity
├── summary.md          # 人类可读汇总（每单元取最优重复）
└── logs/<tool>_<dataset>_<mode>_r<N>.log
```

## 已知口径注意

- genozip 输出对线程数敏感（orf 5.76→5.61 MiB @32t，−2.6%）；GTZ/grz
  输出对线程数确定。跨线程数比较尺寸无效。
- 页缓存：重复运行同一输入有缓存效应；`BENCH_REPEATS` 取最优可部分
  抵消，绝对值跨机器不可比（只比同机同法）。
- CRAM 无"无参考"默认模式（no_ref 需显式选项且比率更差）；bam 模式
  对 CRAM 恒为参考式。
