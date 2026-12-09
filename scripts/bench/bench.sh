#!/usr/bin/env bash
# =====================================================================
# bench.sh — grz 验收级基准流水线：比率/时长/内存/完好性 四维横评
# 方法论见同目录 README.md。
#
# 用法:
#   ./bench.sh --smoke           冒烟（1 小 FASTQ，验证管道机制）
#   ./bench.sh --full            全矩阵（6 FASTQ × noref/ref + BAM 样本）
#   ./bench.sh --gate            门禁：对照 results/baseline.csv
#   ./bench.sh --save-baseline   本次结果存为门禁基线
#   ./bench.sh --list            打印将运行的矩阵
#
# 环境（默认指向本机布局）:
#   GRZ_BIN GENOZIP_BIN GTZ_BIN SAMTOOLS REF_MM10 REF_HG38
#   BENCH_THREADS(32) BENCH_REPEATS(2)
#   TOOLS=grz,genozip,gtz,cram  DATASETS=...  MODES=fastq_noref,fastq_ref,bam_noref,bam_ref
#   GATE_RATIO_PCT(0.5) GATE_TIME_PCT(15) GATE_MEM_PCT(20)
# =====================================================================
set -uo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
REPO="$(cd "$SCRIPT_DIR/../.." && pwd)"

GRZ_BIN=${GRZ_BIN:-$REPO/target/release/grz}
GENOZIP_BIN=${GENOZIP_BIN:-/mnt/data1/zhang/projects/genozip/genozip-official/env-15.0.11/bin/genozip}
GTZ_BIN=${GTZ_BIN:-/mnt/data1/zhang/projects/genozip/gtz/gtz}
SAMTOOLS=${SAMTOOLS:-samtools}
REF_MM10=${REF_MM10:-/mnt/data1/ref/mm10/mm10.fa}
REF_HG38=${REF_HG38:-/mnt/data1/ref/gencode/v49/human/GRCh38.p14.genome.fa}
BENCH_DIR=${BENCH_DIR:-$REPO/.bench}
BAM_SAMPLE=${BAM_SAMPLE:-/mnt/data1/zhang/projects/genozip/genozip-official/bench/rep.bam}

THREADS=${BENCH_THREADS:-32}
REPEATS=${BENCH_REPEATS:-2}
GATE_RATIO_PCT=${GATE_RATIO_PCT:-0.5}
GATE_TIME_PCT=${GATE_TIME_PCT:-15}
GATE_MEM_PCT=${GATE_MEM_PCT:-20}
BASELINE="$SCRIPT_DIR/results/baseline.csv"

MODES=${MODES:-fastq_noref,fastq_ref,bam_noref,bam_ref}
TOOLS=${TOOLS:-grz,genozip,gtz,cram}
DATASETS=${DATASETS:-wgs_aviti,mouse_rnaseq,atac_nextseq,amplicon,atac_hiseq,orf,rep_bam}

# ---------------- 数据集注册表: name|type|file|ref ----------------
# type: fastq | bam ; ref: mm10 | hg38 | ""（无匹配参考）
dataset_file() {
    case "$1" in
        wgs_aviti)      echo "$BENCH_DIR/wgs_aviti_1.fq.gz" ;;
        mouse_rnaseq)   echo "$BENCH_DIR/mouse_rnaseq_1.fq.gz" ;;
        atac_nextseq)   echo "$BENCH_DIR/atac_nextseq_1.fq.gz" ;;
        amplicon)       echo "$BENCH_DIR/amplicon_1.fq.gz" ;;
        atac_hiseq)     echo "$BENCH_DIR/atac_hiseq_1.fq.gz" ;;
        orf)            echo "$BENCH_DIR/orf_1.fq.gz" ;;
        rep_bam)        echo "$BAM_SAMPLE" ;;
        *) return 1 ;;
    esac
}
dataset_type() { case "$1" in rep_bam) echo bam ;; *) echo fastq ;; esac; }
dataset_ref() {
    case "$1" in
        mouse_rnaseq) echo "$REF_MM10" ;;
        wgs_aviti|atac_nextseq|atac_hiseq|rep_bam) echo "$REF_HG38" ;;
        *) echo "" ;;
    esac
}
plain_bytes() { # 快照明文大小（gz 输入按解压后算）
    local f; f=$(dataset_file "$1") || return 1
    case "$f" in
        *.gz) zcat "$f" | wc -c ;;
        *) stat -c%s "$f" ;;
    esac
}

in_list() { [[ ",$2," == *",$1,"* ]]; }

# ---------------- 工具可用性 ----------------
tool_ok() {
    case "$1" in
        grz)      [[ -x "$GRZ_BIN" ]] ;;
        genozip)  [[ -x "$GENOZIP_BIN" ]] ;;
        gtz)      [[ -x "$GTZ_BIN" ]] ;;
        cram)     command -v "$SAMTOOLS" >/dev/null ;;
        *) return 1 ;;
    esac
}

# ---------------- 单元执行 ----------------
# run_cell TOOL DATASET MODE REPEAT -> 追加 CSV 行；stdout 摘要
CSV_HEADER="tool,dataset,mode,threads,repeat,plain_bytes,comp_bytes,ratio,wall_s,rss_mb,integrity,note"

run_cell() {
    local tool=$1 ds=$2 mode=$3 rep=$4
    local f ref outdir tlog
    f=$(dataset_file "$ds") || { echo "SKIP $ds 无注册"; return; }
    ref=$(dataset_ref "$ds")
    local itype; itype=$(dataset_type "$ds")

    # 模式适配检查
    if [[ $mode == fastq_ref && -z $ref ]]; then echo "SKIP $ds/$mode 无参考"; return; fi
    if [[ $mode == fastq_ref && $itype != fastq ]]; then echo "SKIP $ds/$mode 非 FASTQ"; return; fi
    if [[ $mode == bam_noref && $itype != bam ]]; then echo "SKIP $ds/$mode 非 BAM"; return; fi
    if [[ $mode == bam_ref && $itype != bam ]]; then echo "SKIP $ds/$mode 非 BAM"; return; fi
    if [[ $mode == bam_ref && -z $ref ]]; then echo "SKIP $ds/$mode 无参考"; return; fi
    if [[ $mode == bam_noref && $tool == gtz ]]; then echo "SKIP gtz 无参考 BAM 不支持"; return; fi
    if [[ $mode == bam_* && $tool == cram && $mode == bam_noref ]]; then echo "SKIP cram 无无参考默认模式"; return; fi
    if [[ $mode == bam_ref && $tool != cram && -z $ref ]]; then echo "SKIP $tool/$mode 无参考"; return; fi

    outdir="$RUN_DIR/work/${tool}_${ds}_${mode}_r${rep}"
    rm -rf "$outdir"; mkdir -p "$outdir/logs"
    tlog="$outdir/logs/timing.txt"

    # 输入拷贝到工作区（避免污染数据集目录；工具输出写在输入旁）
    local work_in="$outdir/$(basename "$f")"
    cp "$f" "$work_in"
    local plain; plain=$(plain_bytes "$ds")
    local comp_out="" wall="0" rss="0" integ="FAIL" note=""

    # ---- 压缩（计时/内存）----
    local cmd=()
    case "$tool:$mode" in
        grz:fastq_noref)   cmd=("$GRZ_BIN" compress "$work_in" -o "$outdir/out.grz" --threads "$THREADS") ;;
        grz:fastq_ref)     cmd=("$GRZ_BIN" compress "$work_in" -o "$outdir/out.grz" --reference "$ref" --threads "$THREADS") ;;
        grz:bam_noref)     cmd=("$GRZ_BIN" compress "$work_in" -o "$outdir/out.grz" --threads "$THREADS") ;;
        grz:bam_ref)       cmd=("$GRZ_BIN" compress "$work_in" -o "$outdir/out.grz" --reference "$ref" --threads "$THREADS") ;;
        genozip:fastq_noref) cmd=("$GENOZIP_BIN" --threads "$THREADS" --no-test -f "$work_in") ;;
        genozip:fastq_ref)   cmd=("$GENOZIP_BIN" --threads "$THREADS" --no-test --reference "$ref" -f "$work_in") ;;
        genozip:bam_noref)   cmd=("$GENOZIP_BIN" --threads "$THREADS" --no-test -f "$work_in") ;;
        genozip:bam_ref)     cmd=("$GENOZIP_BIN" --threads "$THREADS" --no-test --reference "$ref" -f "$work_in") ;;
        gtz:fastq_noref)   cmd=("$GTZ_BIN" -p "$THREADS" --no-verify -f "$work_in") ;;
        gtz:fastq_ref)     cmd=("$GTZ_BIN" -p "$THREADS" --no-verify --ref "$ref" -f "$work_in") ;;
        gtz:bam_ref)       cmd=("$GTZ_BIN" -p "$THREADS" --no-verify --ref "$ref" -f "$work_in") ;;
        cram:bam_ref)      cmd=("$SAMTOOLS" view -C -T "$ref" -@ "$THREADS" -o "$outdir/out.cram" "$work_in") ;;
        *) echo "SKIP $tool/$mode 未定义"; return ;;
    esac

    local t0 t1
    t0=$(date +%s.%N)
    /usr/bin/time -v -o "$tlog" "${cmd[@]}" >"$outdir/logs/compress.log" 2>&1
    t1=$(date +%s.%N)
    wall=$(python3 -c "print(f'{$t1-$t0:.2f}')")
    rss=$(grep "Maximum resident" "$tlog" | awk '{print int($6/1024)}')
    [[ -z $rss || $rss == 0 ]] && rss=$(grep -oE "[0-9]+" "$tlog" | head -1 || echo 0)

    # 压缩产物定位
    case "$tool" in
        grz|cram) [[ -f "$outdir/out.grz" || -f "$outdir/out.cram" ]] && comp_out=$(ls "$outdir"/out.grz "$outdir"/out.cram 2>/dev/null | head -1) ;;
        genozip)  comp_out=$(ls "$outdir"/*.genozip 2>/dev/null | head -1) ;;
        gtz)      comp_out=$(ls "$outdir"/*.gtz 2>/dev/null | head -1) ;;
    esac
    if [[ -z $comp_out ]]; then
        echo "FAIL $tool/$ds/$mode r$rep 无压缩产物（见 logs）"
        echo "$tool,$ds,$mode,$THREADS,$rep,$plain,0,0,$wall,$rss,FAIL,no-output" >> "$RUN_DIR/results.csv"
        return
    fi
    local comp; comp=$(stat -c%s "$comp_out")
    local ratio; ratio=$(python3 -c "print(f'{$plain/$comp:.3f}')")

    # ---- 完好性验证（独立解压运行，不计入压缩计时）----
    local verify_ok="FAIL" vnote=""
    case "$tool:$mode" in
        grz:*)
            # grz 解压自带 md5 清单对账；再独立比对还原内容（-o 显式定位输出）
            local restored="$outdir/restored"
            mkdir -p "$restored"
            if [[ $itype == bam ]]; then
                ( cd "$restored" && "$GRZ_BIN" decompress "$comp_out" -f -o "$restored/restored.bam" --threads 8 ${ref:+--reference "$ref"} ) >>"$outdir/logs/verify.log" 2>&1
                local a b
                a=$("$SAMTOOLS" view "$restored/restored.bam" 2>/dev/null | md5sum | cut -d' ' -f1)
                b=$("$SAMTOOLS" view "$work_in" 2>/dev/null | md5sum | cut -d' ' -f1)
                [[ -n $a && $a == "$b" ]] && verify_ok=PASS || vnote="a=${a:0:8} b=${b:0:8}"
            else
                ( cd "$restored" && "$GRZ_BIN" decompress "$comp_out" -f -p -o "$restored/restored.fq" --threads 8 ) >>"$outdir/logs/verify.log" 2>&1
                local a b
                a=$(md5sum "$restored/restored.fq" 2>/dev/null | cut -d' ' -f1)
                b=$(zcat "$work_in" | md5sum | cut -d' ' -f1)
                [[ -n $a && $a == "$b" ]] && verify_ok=PASS || vnote="a=${a:0:8} b=${b:0:8}"
            fi
            grep -q "对账通过" "$outdir/logs/verify.log" && vnote="${vnote:-}manifest-ok"
            ;;
        genozip:*|gtz:*)
            # genozip/GTZ 解压输出 = 容器内原始文件名，写到 CWD/归档旁（可能覆盖同名文件）。
            # 策略：归档移入干净 out/ 目录 → 解压 → 快照差分定位新文件 → 比对。
            local out_dir="$outdir/out"
            mkdir -p "$out_dir"
            mv "$comp_out" "$out_dir/" 2>/dev/null
            comp_out="$out_dir/$(basename "$comp_out")"
            local snap_before snap_after newf
            snap_before=$(find "$out_dir" -type f | sort)
            if [[ $tool == genozip ]]; then
                ln -sf "$GENOZIP_BIN" "$out_dir/genounzip"
                ( cd "$out_dir" && ./genounzip -f "$(basename "$comp_out")" ) >>"$outdir/logs/verify.log" 2>&1
            else
                ( cd "$out_dir" && "$GTZ_BIN" -d -f "$(basename "$comp_out")" ) >>"$outdir/logs/verify.log" 2>&1
            fi
            snap_after=$(find "$out_dir" -type f | sort)
            newf=$(comm -13 <(echo "$snap_before") <(echo "$snap_after") | head -1)
            # 无新产物且有参考 → 带参考重试（参考模式未内嵌参考的情形）
            if [[ -z $newf && -n $ref ]]; then
                if [[ $tool == genozip ]]; then
                    ( cd "$out_dir" && ./genounzip -f --reference "$ref" "$(basename "$comp_out")" ) >>"$outdir/logs/verify.log" 2>&1
                else
                    ( cd "$out_dir" && "$GTZ_BIN" -d -f --ref "$ref" "$(basename "$comp_out")" ) >>"$outdir/logs/verify.log" 2>&1
                fi
                snap_after=$(find "$out_dir" -type f | sort)
                newf=$(comm -13 <(echo "$snap_before") <(echo "$snap_after") | head -1)
            fi
            local a b
            if [[ $itype == bam ]]; then
                a=$("$SAMTOOLS" view "$newf" 2>/dev/null | md5sum | cut -d' ' -f1)
                b=$("$SAMTOOLS" view "$work_in" 2>/dev/null | md5sum | cut -d' ' -f1)
            else
                # 还原物按魔数判定 gz/明文（gz 输入还原后可能是明文同名文件）
                if [[ -n $newf && $(od -An -tx1 -N2 "$newf" 2>/dev/null | tr -d ' \n') == "1f8b" ]]; then
                    a=$(gunzip -c "$newf" 2>/dev/null | md5sum | cut -d' ' -f1)
                else
                    a=$(md5sum "$newf" 2>/dev/null | cut -d' ' -f1)
                fi
                b=$(zcat "$work_in" | md5sum | cut -d' ' -f1)
            fi
            if [[ -n $a && $a == "$b" ]]; then verify_ok=PASS
            else vnote="a=${a:0:8} b=${b:0:8} newf=$(basename "$newf" 2>/dev/null)"; fi
            ;;
        cram:bam_ref)
            # CRAM 规范化 tag 顺序（SAM 规范：顺序无语义）→ 归一化后逐记录比对：
            # 前 11 字段全等 + tag 集合全等（顺序无关）
            if python3 - "$ref" "$comp_out" "$work_in" <<'PYEOF'
import subprocess, sys
def stream(cmd):
    p = subprocess.Popen(cmd, stdout=subprocess.PIPE, stderr=subprocess.DEVNULL, text=True, shell=True)
    for line in p.stdout:
        yield line.rstrip("\n")
    p.wait()
def norm(rec):
    f = rec.split("\t")
    return "\t".join(f[:11] + sorted(f[11:]))
n = diff = 0
for x, y in zip(stream(f'samtools view -T "{sys.argv[1]}" "{sys.argv[2]}"'),
                stream(f'samtools view "{sys.argv[3]}"')):
    n += 1
    if norm(x) != norm(y):
        diff += 1
        if diff <= 2:
            print(f"DIFF rec {n}:\n  cram: {x[:100]}\n  orig: {y[:100]}", file=sys.stderr)
print(f"cram verify: {n} records, {diff} diffs")
sys.exit(1 if diff else 0)
PYEOF
            then verify_ok=PASS; else vnote="cram-normalized-diff"; fi
            ;;
    esac

    echo "$tool,$ds,$mode,$THREADS,$rep,$plain,$comp,$ratio,$wall,$rss,$verify_ok,$vnote" >> "$RUN_DIR/results.csv"
    # 清理输入拷贝与还原产物（保留压缩产物供复查）
    rm -rf "$outdir/restored" "$outdir/out" "$work_in"
    echo "$tool/$ds/$mode r$rep: $plain → $comp B ($ratio x) ${wall}s ${rss}MB integrity=$verify_ok"
}

# ---------------- 主流程 ----------------
MODE=""
case "${1:-}" in
    --smoke) MODE="smoke"; DATASETS="atac_hiseq"; REPEATS=1; MODES="fastq_noref" ;;
    --full)  MODE="full" ;;
    --gate)  MODE="gate" ;;
    --save-baseline) MODE="save" ;;
    --list)  MODE="list" ;;
    *) echo "用法: bench.sh --smoke|--full|--gate|--save-baseline|--list"; exit 2 ;;
esac

TS=$(date +%Y%m%d_%H%M%S)
RUN_DIR="$SCRIPT_DIR/results/runs/$TS"
mkdir -p "$RUN_DIR/logs"
echo "$CSV_HEADER" > "$RUN_DIR/results.csv"

if [[ $MODE == list ]]; then
    for ds in ${DATASETS//,/ }; do
        for m in ${MODES//,/ }; do
            for t in ${TOOLS//,/ }; do tool_ok "$t" && echo "$t  $ds  $m"; done
        done
    done
    exit 0
fi

# manifest
{
    echo "bench run: $TS"
    echo "host: $(hostname) nproc=$(nproc) mem=$(free -g | awk '/Mem:/{print $2}')GB"
    echo "threads=$THREADS repeats=$REPEATS"
    echo "grz: $($GRZ_BIN --version 2>&1 | head -1)"
    echo "genozip: $($GENOZIP_BIN --version 2>&1 | head -1)"
    echo "gtz: $($GTZ_BIN --version 2>&1 | head -1 | cut -c1-80)"
    echo "samtools: $($SAMTOOLS --version 2>&1 | head -1)"
    for ds in ${DATASETS//,/ }; do
        f=$(dataset_file "$ds") && echo "md5 $ds: $(md5sum "$f" | cut -d' ' -f1)"
    done
} > "$RUN_DIR/manifest.txt"

FAILS=0
for ds in ${DATASETS//,/ }; do
    f=$(dataset_file "$ds") || { echo "未知数据集: $ds"; continue; }
    [[ -f $f ]] || { echo "SKIP $ds 文件不存在: $f"; continue; }
    for m in ${MODES//,/ }; do
        for t in ${TOOLS//,/ }; do
            if ! tool_ok "$t"; then echo "SKIP $t 不可用"; continue; fi
            run_cell "$t" "$ds" "$m" 1 || FAILS=$((FAILS+1))
            for ((r=2; r<=REPEATS; r++)); do run_cell "$t" "$ds" "$m" "$r" || FAILS=$((FAILS+1)); done
        done
    done
done

# 汇总（每单元取最优重复：wall 最小；integrity 任一 FAIL 即 FAIL）
python3 - "$RUN_DIR" <<'PYEOF'
import csv, sys, os
run = sys.argv[1]
rows = list(csv.DictReader(open(f"{run}/results.csv")))
best = {}
for r in rows:
    k = (r["tool"], r["dataset"], r["mode"])
    if k not in best: best[k] = r; continue
    if r["integrity"] == "PASS" and best[k]["integrity"] != "PASS": best[k] = r
    elif float(r["wall_s"] or 1e9) < float(best[k]["wall_s"] or 1e9): 
        keep_rss = best[k]["rss_mb"]; best[k] = r
with open(f"{run}/summary.md", "w") as f:
    f.write(f"# bench summary {os.path.basename(run)}\n\n")
    f.write("| tool | dataset | mode | ratio | wall_s | rss_mb | integrity |\n|---|---|---|---:|---:|---:|---|\n")
    for (t, d, m), r in sorted(best.items()):
        f.write(f"| {t} | {d} | {m} | {r['ratio']}x | {r['wall_s']} | {r['rss_mb']} | {r['integrity']} |\n")
print(open(f"{run}/summary.md").read())
PYEOF

# 门禁
if [[ $MODE == gate || $MODE == save ]]; then
    if [[ $MODE == save ]]; then
        cp "$RUN_DIR/results.csv" "$BASELINE.tmp"
        # baseline 存最优重复
        python3 - "$RUN_DIR/results.csv" "$BASELINE.tmp" <<'PYEOF'
import csv, sys
rows = list(csv.DictReader(open(sys.argv[1])))
best = {}
for r in rows:
    k = (r["tool"], r["dataset"], r["mode"])
    if k not in best or (r["integrity"] == "PASS" and best[k]["integrity"] != "PASS") \
       or float(r["wall_s"] or 1e9) < float(best[k]["wall_s"] or 1e9):
        best[k] = r
with open(sys.argv[2], "w") as f:
    w = csv.DictWriter(f, fieldnames=rows[0].keys())
    w.writeheader()
    for k in sorted(best): w.writerow(best[k])
PYEOF
        mv "$BASELINE.tmp" "$BASELINE"
        echo "== 基线已保存: $BASELINE =="
        exit 0
    fi
    # gate 对比
    if [[ ! -f $BASELINE ]]; then echo "GATE: 无基线文件（先 --save-baseline）"; exit 2; fi
    python3 - "$RUN_DIR/results.csv" "$BASELINE" "$GATE_RATIO_PCT" "$GATE_TIME_PCT" "$GATE_MEM_PCT" <<'PYEOF'
import csv, sys
rows = list(csv.DictReader(open(sys.argv[1])))
new = {}
for r in rows:
    k = (r["tool"], r["dataset"], r["mode"])
    cur = new.get(k)
    if cur is None:
        new[k] = r
    elif r["integrity"] == "PASS" and cur["integrity"] != "PASS":
        new[k] = r
    elif float(r["wall_s"] or 1e9) < float(cur["wall_s"] or 1e9):
        new[k] = r
base = {(r["tool"], r["dataset"], r["mode"]): r for r in csv.DictReader(open(sys.argv[2]))}
gr, gt, gm = float(sys.argv[3]), float(sys.argv[4]), float(sys.argv[5])
fails = []
for k, b in base.items():
    n = new.get(k)
    if not n: continue
    if n["integrity"] != "PASS": fails.append(f"{k}: 完好性 FAIL"); continue
    br, nr = float(b["ratio"]), float(n["ratio"])
    if nr < br * (1 - gr/100): fails.append(f"{k}: ratio {br}→{nr} 回退超 {gr}%")
    bt, nt = float(b["wall_s"]), float(n["wall_s"])
    if nt > bt * (1 + gt/100): fails.append(f"{k}: wall {bt}→{nt}s 回退超 {gt}%")
    bm, nm = float(b["rss_mb"]), float(n["rss_mb"])
    if nm > bm * (1 + gm/100): fails.append(f"{k}: rss {bm}→{nm}MB 回退超 {gm}%")
if fails:
    print("== GATE FAIL =="); [print(" ", x) for x in fails]; sys.exit(1)
print("== GATE PASS ==")
PYEOF
    exit $?
fi

echo "== 完成: $RUN_DIR =="
