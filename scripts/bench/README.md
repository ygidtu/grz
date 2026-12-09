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

数据集文件从 `genozip-rs/.bench/` 符号链接/复制（路径见 datasets.conf）。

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
