# 探测方案：大文件压缩 wall 归因（P0–P4）

> 状态：**预注册冻结**（跑数前写定，运行后不改；缺陷走勘误）。
> 日期：2026-12-14。触发：公平基准 run `20261214_094756` 报告 §6 优化方向 ①。
> 纪律：先测后建；本方案全部探测用现有二进制/CLI/仪表，**零优化代码**；
> P4 若触发则单独一个"仅测量" commit（默认关闭的环境变量仪表）。

## 0. 问题（单一）

公平基准 default 档：grz 压缩 wall 比 genozip 慢 mouse +33.7% / wgs +106.4% /
orf +100.3%（中位数，32 线程，同机交替）。报告 §6 曾预期优化 ①（大文件默认走
`--fast` 式单通道）可收 wall −30~50%、CPU −60%+。**但已有 fair 数据显示 ① 的
实测上限只有 wall 0~17.6%**（见 §2 先验）——预期不成立，wall 必有其他主导成分。

**探测要回答**：wgs/orf/mouse 上 default 档 wall 的各成分占比——
(a) 逐 section 候选评估、(b) 串行 scan、(c) 批处理并行度（块数 vs 线程数）、
(d) vblock 尺寸、(e) IO/哈希/其他——哪个是最大的可减成分？
据此决定建 ①、建 S3（vblock/并行自适应）、还是新方向（scan/编码流水线化）。

## 1. 代码事实（已核实，file:line）

1. `--fast` = probe-then-fix：首块全候选评估记录 kind→(codec, compressor) 胜者，
   后续块单路编码（`src/container.rs:308 probe_selectors`、`:237-242` 单路路径）。
   输入磁盘字节 > 1 GiB 自动启用（`src/main.rs:482 LARGE_INPUT_BYTES`）。
   注释载历史实测：BAM 样本 flush 7s→2s、尺寸 +0.04%；perf 曾测 LZMA 候选占 ~73%
   （LZMA 现已默认排除，该占比失效，需 P3 重测）。
2. default（`Strategy::Auto`）每 section 候选 = `Codec::pick` × {Stored, Flate,
   Brotli, Lz4, Zstd, Bzip2}（LZMA 默认跳过，`container.rs:277`）
   + Bsc（仅 QUAL/TAGS，`:292`）+ DnaCtx（仅 BAM SEQ_PACKED，`:298`）→ 6–8 次全量编码/section。
3. 仪表：`GRZ_TIMING=1` → `wall/scan/probe/flush/other` 分解（`container.rs:421,500-509`；
   S1 已修收尾 flush 漏计）。
4. 并行结构：块攒到 `batch.len() >= threads` 才并行 flush（`container.rs:466`），
   否则全部落 EOF 收尾 flush（`:485-498`）→ **并行度 = min(VBlock 数, 线程数)**；
   `flush_batch` 内 rayon par_iter 逐块并行、collect 保序（`container.rs:541-560`）。
5. VBlock 自适应 = 输入磁盘字节/128，钳制 [4MB, 16MB]（`src/main.rs:491-501`）；
   显式入口 `--vblock-mb`（`main.rs:57-61`）。本基准 6 数据集输入 17–134MB
   → **全部触 4MB 下限**。块数推算（明文字节/4MB）：atac≈9、mouse≈17、wgs≈27、
   orf≈34、vcf≈15、bam≈4–5（BAM 明文尺寸待 `grz info` 实测）。
6. `grz info` 输出 VBlock 尺寸/数量 + 按 kind 聚合的 section breakdown
   （codec/compressor/还原字节/压缩字节）（`main.rs:934-945`）→ P2/P3 零仪表取数。
7. `--compressor <name>` → `Strategy::Fixed`（单压缩器、pick 定 codec、无 bsc/DnaCtx；
   `main.rs:528`、`compress.rs:190`）→ P3 单压缩器下限实验入口。
8. fair run 的 grz 产物未清理（`results/runs/20261214_094756/work/*__default__grz/out.grz`
   保留）→ P2 的 info 可直接复用，省一轮压缩。

## 2. 先验证据（P0 的预期结果，来自 run `20261214_094756/summary_fair.md`）

fast 档 vs default 档（中位数；wall/CPU 单位 s，体积单位 B）：

| 数据集 | wall def→fast | Δwall | CPU def→fast | ΔCPU | 体积 def→fast | Δ体积 |
|---|---|---:|---|---:|---|---:|
| atac_nextseq | 2.21→2.21 | 0% | 7.03→3.78 | −46% | 2,131,050→2,131,056 | +6 B |
| mouse_rnaseq | 3.97→3.27 | −17.6% | 20.12→7.90 | −61% | 8,688,103→8,688,147 | +44 B |
| wgs_aviti | 6.15→5.24 | −14.8% | 51.13→19.91 | −61% | 7,426,952→7,427,023 | +71 B |
| orf | 6.21→5.52 | −11.1% | 39.46→22.07 | −44% | 6,264,594→6,265,617 | +1,023 B |
| rep_bam | 3.39→2.83 | −16.5% | 35.13→19.62 | −44% | 6,740,405→7,113,694 | **+5.54%** |
| vcf_1m | 5.34→4.41 | −17.4% | 23.56→14.33 | −39% | 330,124→330,160 | +36 B |

推论（待 P0 正式对账确认）：
- ① 的 wall 收益上限 0~17.6%，**远低于报告 §6 的 −30~50% 预期**（需勘误）；
- 即便 ① 全采纳，fast 档 wall 仍比 genozip 慢 wgs +96.3% / orf +122.6% / mouse +22.0%
  → wall 差距的大头不在候选评估，必有主导成分未被识别；
- BAM 锁胜者有 +5.54% 体积代价（首块胜者不泛化？P4 验证）；FASTQ/VCF 代价 ~0（<0.02%）。

**未解矛盾（探测必须裁决）**：rep_bam 块数推算 4–5 个，但 fair 数据 CPU/wall =
35.13/3.39 = 10.4×，超过块数上限 → 要么 rayon 空闲自旋膨胀 user CPU（测量口径问题），
要么块数模型错（BAM 明文尺寸/scan 行为与假设不符）。P1+P2 用实测块数与
GRZ_TIMING 内部分解裁决。**含义**：CPU 数字对低块数数据集（bam/vcf/atac）可疑，
本探测以 wall 与 RSS 为主口径，CPU 为辅证。

## 3. 探测设计

### P0 — ① 上限正式对账（现有 CSV，零机时）

- 脚本：`scripts/probe/p0_recap.py`，输入 run `20261214_094756/results_fair.csv`；
  重算上表（中位数/极差/Δ），产出 `probe_p0.md` 对账表。
- 决策（预声明）：
  - 复现 §2 数字（Δwall < 20%）→ ① 降级为次级杠杆（CPU/内存杠杆），探测重心在 P1 分解；
  - 若复现出 Δwall ≥ 30%（与 summary 矛盾，说明 CSV 解析有误）→ 暂停，先修对账脚本（K5）。

### P1 — wall 分解（GRZ_TIMING，零代码改动）

- 6 数据集 × {default, fast} × 3 轮，`GRZ_TIMING=1` + `/usr/bin/time -v`，
  轮内两模式交替（奇偶反序），记录负载；脚本 `scripts/probe/p1_timing.sh`。
- 产出：每数据集×模式的 wall = scan+probe+flush+other 占比表（`probe_p1.md`）。
- 决策（预声明，default 档、大 FASTQ（mouse/wgs/orf）中位）：
  - flush ≥ 50% → 编码路径主导 → P2/P3 裁决 ① vs S3；
  - scan+other ≥ 40% → 串行路径主导 → **①② 作为 wall 杠杆双双击杀（K1）**，
    新方向 = scan/编码流水重叠或 scan 提速；
  - fast 档 probe 占比 > 15% → 首块探测本身贵，① 的子选项 = 缩小探测块/降候选。

### P2 — 块数与并行度实测 + vblock 敏感性（CLI，零代码改动）

- (a) 对 fair 产物直接 `grz info`：实测 6 数据集 VBlock 尺寸/数量（裁决 §2 矛盾）；
- (b) vblock 敏感性：mouse/wgs/orf × `--vblock-mb {1,2,4,8,16}` × default × 3 轮
  → wall/体积/峰值 RSS 曲线；每变体做 round-trip 完好性（md5 对账）；
  脚本 `scripts/probe/p2_vblock.sh`。
- 决策（预声明）：
  - 小 vblock（1–2MB）wall −≥20% 且体积回退 ≤0.5% → **S3 升主杠杆**（① 降级）；
  - 小 vblock wall 收益 <10% 或体积回退 >0.5% → S3 作为 wall 杠杆击杀（K2，
    压缩器上下文变短的体积代价真实存在）；
  - 大 vblock（8–16MB）体积 −≥1% → 记入 max-ratio 档素材（不动 default）。

### P3 — CPU 成分与单压缩器下限（CLI + 减法，零代码改动）

- (a) `--compressor zstd`（及 brotli）定点跑 mouse/wgs/orf default 路径 × 3 轮
  → "单压缩器下限" wall/CPU/体积（`Strategy::Fixed` 无 bsc/DnaCtx，是纯下限）；
- (b) 候选评估成本 = default − fast 的差值（P0/P1 数据已有）；
  scan/IO 成本 = P1 的 scan+other；三者对账应近似覆盖 wall（闭合差 >15% 记测量缺陷，K5）；
- (c) `grz info` breakdown：按 kind 的体积归因（比率侧，回答"哪个段在吃体积"）；
- 脚本 `scripts/probe/p3_compose.sh`；产出 `probe_p3.md` 成分表。
- 决策（预声明）：
  - 候选评估 wall 占比 <20%（P1 flush 中再扣除下限）→ ① 全杀（K3）；
  - 候选评估 CPU 占比 >50% 但 wall 占比 <20% → ① 仅存为 CPU/内存杠杆
    （忙机/单线程场景有意义），是否落地另议；
  - fast 档 wall ≈ 固定压缩器下限 wall → fast 单路已到底，剩余 wall 全在
    scan/并行结构 → 支持 P1 串行假设或 S3。

### P4 — 胜者稳定性（仅当 P1–P3 支持继续 ① 才执行）

- 触发条件：P1 flush ≥50% 且 P2 无效（K2 成立）且 P3 候选评估 wall 占比 ≥20%。
- 最小仅测量改动（单独 commit、环境变量 `GRZ_WINNER_LOG` 默认关）：
  dump 每块每 kind 的全评估胜者 vs 首块胜者、及尺寸差。
- 6 数据集 × default × 1 轮 → 每 kind 胜者漂移率 + 锁定体积损失分布。
- 决策（预声明）：
  - FASTQ/VCF 任一数据集锁定体积损失 >1% → 格式无关降阈值击杀（K4），改按格式策略；
  - BAM 漂移率 >30% kind → 解释 fast BAM +5.54% 机制；BAM 维持全评估（若 ① 落地）。

## 4. 击杀标准汇总（冻结）

| # | 条件 | 动作 |
|---|---|---|
| K1 | P1：scan+other ≥40% wall（default，大 FASTQ 中位） | ①② 作为 wall 杠杆击杀，转串行路径优化 |
| K2 | P2：小 vblock wall 收益 <10% 或体积回退 >0.5% | S3 作为 wall 杠杆击杀 |
| K3 | P1+P3：候选评估 wall 占比 <20% | ① 全杀（CPU 占比 >50% 时可另议 CPU 杠杆） |
| K4 | P4：FASTQ/VCF 锁定体积损失 >1% | 格式无关降阈值击杀，改按格式 |
| K5 | 任何探测发现口径缺陷（对账不闭合 >15%/负载异常/轮次污染） | 暂停探测，先修协议再重跑，不叠加结论 |

## 5. 建设决策矩阵（预声明：探测结论 → 建设动作直接映射）

- P1 flush 主导 + P2 小 vblock 有效 → **先建 S3**（vblock/并行自适应），之后在 S3 上重评 ①；
- P1 flush 主导 + P2 无效 + P3 候选评估 wall 占比 ≥20% → **建 ①'**（降阈值/探测改进），
  验收线按 §6（wall 目标已按 P0 证据从 −30~50% 下修）；
- P1 串行主导 → 新方向立项（scan/编码流水），①② 搁置；
- 一切建设遵守：先测后建、一 commit 一单元、gate 无回退、完好性 100%。

## 6. 验收阈值（对后续建设，冻结）

- 完好性 100%（gate 现行为准）；体积回退 ≤0.5%/数据集（`GATE_RATIO_PCT`）；
  内存回退 ≤20%；wall 无任何数据集回退 >10%（超出机器噪声带 ±10%）；
- 主目标：大 FASTQ（wgs/orf/mouse）default 档 wall 中位 vs 现状
  （6.15 / 6.21 / 3.97 s，run `20261214_094756`）改善 ≥20%
  ——**从报告 §6 的 −30~50% 下修**，依据 §2 先验（① 实测上限 0~17.6%）；
- 复现：探测脚本 + 原始 CSV + timing 日志 + manifest（负载/版本/数据集 md5，
  沿用 fair 的 6 数据集 md5）全部落 `results/runs/<ts>_probe/`。

## 7. 交付物与顺序

| 步骤 | 产物 | 预估机时 |
|---|---|---|
| 本方案 | `docs/PROBE_compression_wall.md`（commit 冻结） | — |
| P0 | `scripts/probe/p0_recap.py` + `probe_p0.md` | 分钟级（零机时） |
| P1 | `scripts/probe/p1_timing.sh` + `probe_p1.md` + 日志 | ~15 分钟 |
| P2 | `scripts/probe/p2_vblock.sh` + `probe_p2.md` + 日志 | ~20 分钟 |
| P3 | `scripts/probe/p3_compose.sh` + `probe_p3.md` + 日志 | ~10 分钟 |
| 决策点 | 按 §5 矩阵定建设动作；报告 §6 勘误（① 预期校准）；TASK_PLAN 补记 | — |
| P4（仅触发时） | 仅测量 commit + `probe_p4.md` | ~10 分钟 |

数据口径：全部沿用 fair run 数据集（md5 见 `results/runs/20261214_094756/manifest.txt`）；
BAM 比率分母 = BGZF 文件字节（沿用 bench 约定）；机器负载随 manifest 记录。

---

## 执行记录（2026-12-14，冻结后追加——原文不改）

- **P1 已实际执行**（借"代码块级对比分析"之测量，GRZ_TIMING × 6 数据集）：
  scan+other 占 wall = atac 51% / mouse 45% / wgs 53% / vcf 40% / **orf 73%** / bam 21%
  → **K1 对 FASTQ/VCF 触发**（串行路径主导），主杠杆 = R1（二次方重扫修复）；
  BAM 为 flush 主导（79%），归 R3/R2b 管。
- **P2 缩放定律顺带验证**：scan ∝ vblock（0.98/3.57/13.85s @ 1/4/16MB，预测误差 <8%），
  证实冗余因子 = vblock/64KB；`--vblock-mb 16` 附带产出比率杠杆数据（orf −4.0%）。
- **P3 定点实验已做**（`--compressor` 定点 × orf/vcf/bam）：bzip2 为 VCF flush 主成本
  （auto 3.28 ≈ bzip2 定点 3.25）；压缩器边际成本阶梯 bzip2≳brotli > zstd > flate≈lz4。
- **R1 落地**：填-扫分离（含巨记录保进步路径），6 数据集 .grz md5 逐字节不变，
  wall −48~−57%（自比；run `20261214_141855`）。
- **§5 矩阵走位**：K1 触发 → "转串行路径优化"兑现（R1）；R1 之后 flush 重新成为
  wall 主导成分，§5 的"flush 主导 → 建 ①'"分支以 R2a 形式复活（probe-then-fix 降默认、
  BAM 排除），另加 R3（BAM 解压）与 R9（bsc 参数）。
- **§6 预期勘误**："wall −30~50%"为当时未实测预期；P0 实测 ① 单独上限 = wall 0~17.6%。
  实际落地为 R1+R2a 组合：大 FASTQ 自比 −54~−70%（超原预期，但归因非 ① 单独）。
- **P4 未执行**：R2a 直接以 fast 档实测体积代价（≤0.016%）+ bench 体积门禁覆盖漂移风险；
  胜者漂移仪表留作 R2b（BAM 继承机制）前置。
- 详见 `docs/GRZ_TASK_PLAN.md` "四步改进执行"块。
