#!/usr/bin/env bash
# =====================================================================
# cross_eval.sh — grz 固定横向评测「硬评价指标」
#
# 固定测试项：FASTQ(mouse_rnaseq, orf) · BAM(rep.bam) · VCF(bp_1m)
#             × grz / genozip / gtz / xz
# 测量分工：
#   - 计时 + 峰值内存 → hyperfine（多跑、均值±σ、去离群、预热；-S shell 支持 cd/管道）
#   - 压缩率 ratio + 完整性 integrity → 本脚本自定（输出体积 stat；解压还原 md5/samtools 对账）
#
# 本脚本是 grz 压缩优化进度的**约定沟通标准**：每次优化后运行，用 --compare
# 报「grz 比率相对基线动了多少」；report 报「grz 距该数据集最优还差多少」。
# 数据集不入库（.bench/ 被 gitignore），以 manifest 记录 md5 保证可复现；
# 基线 cross_eval_baseline.csv 入库。
#
# 用法:
#   ./cross_eval.sh             跑全矩阵 → results/runs/<ts>/ + 控制台报告
#   ./cross_eval.sh --save      把本次结果存为基线（cross_eval_baseline.csv，入库）
#   ./cross_eval.sh --compare   跑矩阵并与基线对比，输出 grz 比率 delta
#   ./cross_eval.sh --grz-only  只重跑 grz（竞品行复用基线，不再压测）；report 出
#                               「grz vs 最优竞品」、并自动 compare 出「grz 新 vs 基线」进度。
#                               竞品只评一次——这是默认评测节奏，除非换测试用例才跑全量。
#
# 环境（均有默认值，指向本机布局）:
#   GRZ_BIN GENOZIP_BIN GTZ_BIN SAMTOOLS HYPERFINE
#   BENCH_DIR BAM_SAMPLE BENCH_VCF
#   BENCH_THREADS(32) XZ_LEVEL(9) BENCH_RUNS(3)
#
# 口径（影响解读，务必随结果附带）:
#   - 压缩率分母：FASTQ/VCF 按明文（.gz 解压后），BAM 按 .bam 文件本身（BGZF 大小，沿用
#     bench.sh）；BAM 相对裸内容压缩率高约一量级。
#   - xz 的 FASTQ 喂明文（zcat 流式）：.fq.gz 已是 gzip，xz 直接压几乎无收益、口径失真。
#   - gtz 压 BAM 必须 --ref（无参考不支持，标 SKIP）；gtz 退出码 139 为已知 segfault-on-exit，
#     产物有效，hyperfine --ignore-failure=139 放行，以产物存在为准。
#   - 计时/内存为 32t、热缓存（--warmup 1）下 hyperfine 多跑均值；内存随 --threads 缩放，
#     跨工具同线程数才可比。
# =====================================================================
set -uo pipefail
SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
REPO="$(cd "$SCRIPT_DIR/../.." && pwd)"

GRZ_BIN=${GRZ_BIN:-$REPO/target/release/grz}
GENOZIP_BIN=${GENOZIP_BIN:-/mnt/data1/zhang/projects/genozip/genozip-official/env-15.0.11/bin/genozip}
GTZ_BIN=${GTZ_BIN:-/mnt/data1/zhang/projects/genozip/gtz/gtz}
SAMTOOLS=${SAMTOOLS:-samtools}
HYPERFINE=${HYPERFINE:-hyperfine}
BENCH_DIR=${BENCH_DIR:-$REPO/.bench}
BAM_SAMPLE=${BAM_SAMPLE:-/mnt/data1/zhang/projects/genozip/genozip-official/bench/rep.bam}
BENCH_VCF=${BENCH_VCF:-/tmp/opencode/bp_1m.vcf}
THREADS=${BENCH_THREADS:-32}
XZ_LEVEL=${XZ_LEVEL:-9}
RUNS=${BENCH_RUNS:-3}
BASELINE="$SCRIPT_DIR/cross_eval_baseline.csv"

# ---- 数据集注册: name|format|file ----
DATASETS=(
    "mouse_rnaseq|fastq|$BENCH_DIR/mouse_rnaseq_1.fq.gz"
    "orf|fastq|$BENCH_DIR/orf_1.fq.gz"
    "rep_bam|bam|$BAM_SAMPLE"
    "bp1m_vcf|vcf|$BENCH_VCF"
)
TOOLS=(grz genozip gtz xz)
CSV_HEADER="tool,dataset,format,plain_bytes,comp_bytes,ratio,wall_s,wall_std,mem_mib,mem_std,integrity"

# ---------------- 工具函数 ----------------
plain_bytes() { # 明文口径同 bench.sh：.gz 按解压后，其余按文件字节
    local f=$1
    case "$f" in
        *.gz) zcat "$f" | wc -c ;;
        *)    stat -c%s "$f" ;;
    esac
}
orig_content_md5() { # 原始内容 md5（按格式归一）
    local fmt=$1 f=$2
    case "$fmt" in
        fastq) zcat "$f" | md5sum | cut -d' ' -f1 ;;
        bam)   "$SAMTOOLS" view "$f" 2>/dev/null | md5sum | cut -d' ' -f1 ;;
        vcf)   case "$f" in *.gz) zcat "$f" ;; *) cat "$f" ;; esac | md5sum | cut -d' ' -f1 ;;
    esac
}
content_md5_of() { # 还原物按格式归一 md5（gz 自动 gunzip；bam 走 samtools）
    local fmt=$1 nf=$2
    [[ -z $nf || ! -f $nf ]] && { echo ""; return; }
    case "$fmt" in
        bam) "$SAMTOOLS" view "$nf" 2>/dev/null | md5sum | cut -d' ' -f1 ;;
        *)   if [[ $(od -An -tx1 -N2 "$nf" 2>/dev/null | tr -d ' \n') == "1f8b" ]]; then
                 gunzip -c "$nf" 2>/dev/null | md5sum | cut -d' ' -f1
             else md5sum "$nf" 2>/dev/null | cut -d' ' -f1; fi ;;
    esac
}

# ---------------- 单元执行 ----------------
run_cell() {
    local tool=$1 ds=$2 fmt=$3 infile=$4
    # gtz 压 BAM 必须 --ref（无参考不支持）——标 SKIP
    if [[ $tool == gtz && $fmt == bam ]]; then
        echo "SKIP $tool/$ds: GTZ BAM 需 --ref"
        echo "$tool,$ds,$fmt,0,0,0,0,0,0,0,SKIP-gtz-bam-needs-ref" >> "$RUN_CSV"
        return
    fi
    local workdir="$RUN_DIR/work/${tool}_${ds}"
    rm -rf "$workdir"; mkdir -p "$workdir"
    cp "$infile" "$workdir/"
    local in="$workdir/$(basename "$infile")"
    local bn; bn=$(basename "$in")
    local plain_n; plain_n=$(plain_bytes "$infile")

    # ---- 构造 hyperfine 命令（统一 -S shell：支持 cd/管道/重定向）----
    local cmd artifact
    case "$tool" in
        grz)     cmd="$GRZ_BIN compress '$in' -o '$workdir/out.grz' --threads $THREADS -f"; artifact="$workdir/out.grz" ;;
        genozip) cmd="cd '$workdir' && $GENOZIP_BIN --threads $THREADS --no-test -f '$bn'"; artifact="" ;;
        gtz)     cmd="cd '$workdir' && $GTZ_BIN --no-verify -p $THREADS -f '$bn'"; artifact="" ;;
        xz)
            # FASTQ 喂明文（xz 压 gzip 流无收益、口径失真）；BAM/VCF 直接压文件字节
            if [[ $fmt == fastq ]]; then cmd="zcat '$in' | xz -$XZ_LEVEL -c > '$workdir/out.xz'"
            else cmd="xz -$XZ_LEVEL -k -c '$in' > '$workdir/out.xz'"; fi
            artifact="$workdir/out.xz" ;;
        *) echo "SKIP 未知工具 $tool"; return ;;
    esac

    # ---- hyperfine 计时 + 峰值内存（多跑均值±σ；--ignore-failure=139 放行 gtz segfault）----
    "$HYPERFINE" -S --runs "$RUNS" --warmup 1 \
        --metrics time_wall_clock,memory_peak_resident \
        --export-json "$workdir/hf.json" \
        --ignore-failure=139 \
        "$cmd" > "$workdir/hf.log" 2>&1

    local parsed; parsed=$(python3 - "$workdir/hf.json" <<'PY'
import json,sys
try:
    s=json.load(open(sys.argv[1]))['results'][0]['summary']
    t=s['time_wall_clock']; m=s['memory_peak_resident']
    # --runs 1 时 hyperfine 的 stddev 为 null，按 0 处理（避免 None 格式化抛异常）
    g=lambda d,k:(float(d[k]) if d.get(k) is not None else 0.0)
    print(f"{g(t,'mean'):.2f} {g(t,'stddev'):.2f} {g(m,'mean')/1048576:.1f} {g(m,'stddev')/1048576:.1f}")
except Exception:
    print("0 0 0 0")
PY
)
    local wall wall_std mem mem_std
    read -r wall wall_std mem mem_std <<< "$parsed"

    # ---- 定位产物（genozip/gtz 命名依工具，事后搜）----
    if [[ $tool == genozip ]]; then artifact=$(ls "$workdir"/*.genozip 2>/dev/null | head -1)
    elif [[ $tool == gtz ]]; then artifact=$(ls "$workdir"/*.gtz 2>/dev/null | head -1); fi

    if [[ -z $artifact || ! -f $artifact ]]; then
        echo "FAIL $tool/$ds 无产物（见 $workdir/hf.log）"; tail -3 "$workdir/hf.log"
        echo "$tool,$ds,$fmt,$plain_n,0,0,$wall,$wall_std,$mem,$mem_std,FAIL-no-output" >> "$RUN_CSV"; return
    fi
    local comp; comp=$(stat -c%s "$artifact")
    local ratio; ratio=$(python3 -c "print(f'{$plain_n/$comp:.3f}')")

    # ---- 完整性（自定）：解压还原 → 内容 md5 对账；genozip/gtz 在干净子目录解压 ----
    local a="" b
    b=$(orig_content_md5 "$fmt" "$infile")
    case "$tool" in
        grz)
            local ext; case "$fmt" in fastq) ext=fq;; bam) ext=bam;; vcf) ext=vcf;; esac
            ( cd "$workdir" && "$GRZ_BIN" decompress "$(basename "$artifact")" -o "restored.$ext" -f --threads 8 ) >"$workdir/v.log" 2>&1
            a=$(content_md5_of "$fmt" "$workdir/restored.$ext") ;;
        genozip|gtz)
            local vdir="$workdir/verify"; rm -rf "$vdir"; mkdir -p "$vdir"
            cp "$artifact" "$vdir/"; local ab; ab=$(basename "$artifact")
            if [[ $tool == genozip ]]; then
                ( cd "$vdir" && ln -sf "$GENOZIP_BIN" genounzip && ./genounzip -f "$ab" ) >"$workdir/v.log" 2>&1
            else
                ( cd "$vdir" && "$GTZ_BIN" -d -f "$ab" ) >"$workdir/v.log" 2>&1 || true
            fi
            local nf; nf=$(find "$vdir" -type f ! -name "*.genozip" ! -name "*.gtz" | head -1)
            a=$(content_md5_of "$fmt" "$nf") ;;
        xz)
            a=$(xz -d -c "$artifact" 2>/dev/null | md5sum | cut -d' ' -f1)
            if [[ $fmt == fastq ]]; then b=$(zcat "$in" | md5sum | cut -d' ' -f1)
            else b=$(md5sum "$in" | cut -d' ' -f1); fi ;;
    esac
    local integ; if [[ -n $a && $a == "$b" ]]; then integ=PASS; else integ="FAIL(a=${a:0:8} b=${b:0:8})"; fi

    echo "$tool,$ds,$fmt,$plain_n,$comp,$ratio,$wall,$wall_std,$mem,$mem_std,$integ" >> "$RUN_CSV"
    echo "$tool/$ds: ratio=$ratio wall=${wall}±${wall_std}s mem=${mem}±${mem_std}MiB integ=$integ"
    rm -rf "$workdir"
}

# ---------------- 汇总报告 ----------------
report() {
    python3 - "${1:-$RUN_CSV}" <<'PYEOF'
import csv, sys
from collections import defaultdict
rows=list(csv.DictReader(open(sys.argv[1])))
data=defaultdict(dict)
for r in rows: data[r['dataset']][r['tool']]=r
order=['mouse_rnaseq','orf','rep_bam','bp1m_vcf']
def ok(r): return r and float(r['ratio'])>0
print("\n=== grz vs 最优（压缩比率，越大越好；最优=该数据集所有工具中的最高比率，作比较基准）===")
print("绝对差 = grz − 最优（≤0）；相对差 = (grz−最优)/最优×100。负=劣于最优，0=即最优。")
print(f"{'数据集':<14}{'tool':<8}{'比率':>10}{'最优比率':>10}{'绝对差':>9}{'相对差%':>10}")
for ds in order:
    if ds not in data: continue
    valid=[float(r['ratio']) for r in data[ds].values() if ok(r)]
    if not valid: continue
    best=max(valid)
    for tool in ('grz',):
        g=data[ds].get(tool)
        if not ok(g): continue
        gr=float(g['ratio']); d=gr-best
        rel=d/best*100 if best else 0
        print(f"{ds:<14}{tool:<8}{gr:>10.3f}{best:>10.3f}{d:>+9.3f}{rel:>+9.1f}%")
npass=sum(1 for r in rows if r['integrity']=='PASS'); ntot=sum(1 for r in rows if not r['integrity'].startswith('SKIP'))
print(f"\n完整性: {npass}/{ntot} PASS")
PYEOF
}

# ---------------- 基线对比 ----------------
compare() {
    if [[ ! -f $BASELINE ]]; then echo "无基线文件（先 --save）"; exit 2; fi
    python3 - "$RUN_CSV" "$BASELINE" <<'PYEOF'
import csv, sys
from collections import defaultdict
def load(p):
    d=defaultdict(dict)
    for r in csv.DictReader(open(p)): d[r['dataset']][r['tool']]=r
    return d
cur=load(sys.argv[1]); base=load(sys.argv[2])
order=['mouse_rnaseq','orf','rep_bam','bp1m_vcf']
def ok(r): return r and float(r['ratio'])>0
print("=== grz 压缩比率：基线 → 现（相对差正=改善）===")
print(f"{'数据集':<14}{'tool':<8}{'基线':>10}{'现':>10}{'相对差%':>10}")
for ds in order:
    if ds not in cur: continue
    for tool in ('grz',):
        g=cur[ds].get(tool); gb=base.get(ds,{}).get(tool)
        if not ok(g): continue
        cr=float(g['ratio']); br=float(gb['ratio']) if ok(gb) else 0
        d=f"{(cr-br)/br*100:+.1f}%" if br else "n/a(新行)"
        brs=f"{br:>10.3f}" if br else f"{'n/a':>10}"
        print(f"{ds:<14}{tool:<8}{brs}{cr:>10.3f}{d:>10}")
PYEOF
}

# ---------------- 主流程 ----------------
MODE=${1:-run}
GRZ_ONLY=0
[[ $MODE == --grz-only ]] && GRZ_ONLY=1
TS=$(date +%Y%m%d_%H%M%S)
RUN_DIR="$SCRIPT_DIR/results/runs/cross_$TS"
mkdir -p "$RUN_DIR/logs"
RUN_CSV="$RUN_DIR/results.csv"
echo "$CSV_HEADER" > "$RUN_CSV"

# manifest：环境 + 工具版本 + 数据集 md5（可复现凭据）
{
    echo "cross_eval run: $TS  mode=$MODE"
    echo "host: $(hostname) nproc=$(nproc)"
    echo "threads=$THREADS xz_level=$XZ_LEVEL runs=$RUNS warmup=1"
    echo "hyperfine: $($HYPERFINE --version 2>&1 | head -1)"
    echo "grz: $($GRZ_BIN --version 2>&1 | head -1)"
    echo "grz git: $(git -C "$REPO" rev-parse --short HEAD 2>/dev/null || echo '?')$(git -C "$REPO" status --porcelain 2>/dev/null | head -1 >/dev/null && [[ -n $(git -C "$REPO" status --porcelain -- src/ 2>/dev/null) ]] && echo ' src-dirty' || true)"
    echo "genozip: $($GENOZIP_BIN --version 2>&1 | head -1)"
    echo "samtools: $($SAMTOOLS --version 2>&1 | head -1)"
    for entry in "${DATASETS[@]}"; do
        IFS='|' read -r ds fmt f <<< "$entry"
        [[ -f $f ]] && echo "md5 $ds: $(md5sum "$f" | cut -d' ' -f1)  ($f)"
    done
} > "$RUN_DIR/manifest.txt"

for entry in "${DATASETS[@]}"; do
    IFS='|' read -r ds fmt infile <<< "$entry"
    [[ -f $infile ]] || { echo "SKIP $ds 文件不存在: $infile"; continue; }
    for tool in "${TOOLS[@]}"; do
        # grz-only 模式：竞品只评一次（已在基线），后续只重跑 grz
        [[ $GRZ_ONLY == 1 && $tool != grz ]] && continue
        case "$tool" in
            grz)     [[ -x $GRZ_BIN ]] || { echo "SKIP grz 无"; continue; } ;;
            genozip) [[ -x $GENOZIP_BIN ]] || { echo "SKIP genozip 无"; continue; } ;;
            gtz)     [[ -x $GTZ_BIN ]] || { echo "SKIP gtz 无"; continue; } ;;
            xz)      command -v xz >/dev/null || { echo "SKIP xz 无"; continue; } ;;
        esac
        run_cell "$tool" "$ds" "$fmt" "$infile"
    done
done

# grz-only：竞品行从基线补齐成合并视图（grz 新 + 竞品固定），供 report 算"grz vs 最优竞品"
REPORT_CSV="$RUN_CSV"
if [[ $GRZ_ONLY == 1 ]]; then
    if [[ -f $BASELINE ]]; then
        REPORT_CSV="$RUN_DIR/combined.csv"
        python3 - "$BASELINE" "$RUN_CSV" "$REPORT_CSV" <<'PYEOF'
import csv, sys
rows=list(csv.DictReader(open(sys.argv[1])))
comp=[r for r in rows if r['tool']!='grz']
grz=[r for r in csv.DictReader(open(sys.argv[2])) if r['tool']=='grz']
with open(sys.argv[3],'w') as f:
    w=csv.DictWriter(f,fieldnames=rows[0].keys()); w.writeheader()
    for r in comp+grz: w.writerow(r)
PYEOF
    else
        echo "WARN: --grz-only 需先有基线（跑一次完整 --save）；无法补竞品行"
    fi
fi

report "$REPORT_CSV"

if [[ $GRZ_ONLY == 1 ]]; then
    echo; compare   # grz 新比率 vs 基线 grz（进度）
else
    case "$MODE" in
        --save)
            cp "$RUN_CSV" "$BASELINE.tmp"
            python3 - "$RUN_CSV" "$BASELINE.tmp" <<'PYEOF'
import csv, sys
rows=list(csv.DictReader(open(sys.argv[1])))
best={}
for r in rows:
    k=(r['tool'],r['dataset'])
    if k not in best or (r['integrity']=='PASS' and best[k]['integrity']!='PASS'):
        best[k]=r
with open(sys.argv[2],'w') as f:
    w=csv.DictWriter(f,fieldnames=rows[0].keys()); w.writeheader()
    for k in sorted(best): w.writerow(best[k])
PYEOF
            mv "$BASELINE.tmp" "$BASELINE"
            echo "== 基线已存: $BASELINE =="
            ;;
        --compare) compare ;;
    esac
fi
echo "== 完成: $RUN_DIR =="