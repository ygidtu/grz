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
#   ./bench.sh --fair            正式公平对比（grz vs genozip，见下）
#
# --fair 方法论（与门禁模式的区别）:
#   - 档位对齐：default↔default、fast↔grz（无旗标，2026-12-15 撤 --fast）/genozip --fast、
#     best↔grz --best/genozip --best（grz 参数 2026-12-15 前名 --max-ratio）；
#   - 双向计时：压缩与解压都计时（/usr/bin/time -v → wall/user/sys/峰值RSS）；
#   - warm-up 1 轮（round=0，不入统计）+ 计时轮（default 5 轮、fast/best 3 轮）；
#   - 同一轮内两工具交替执行（奇数轮反序），抵消机器负载漂移；
#   - 统计取中位数（附均值/极差）；完好性独立校验（末轮产物 md5 对账）；
#   - 解压输出口径对齐：FASTQ/BAM 两工具各自还原 gz/BGZF（对称）；
#     VCF 用 grz -p 对齐 genozip 的纯文本还原；
#   - genozip 压缩带 --no-test（计时与验证分离，grz 默认亦不做解压自检）。
#
# 环境（默认指向本机布局）:
#   GRZ_BIN GENOZIP_BIN GTZ_BIN SAMTOOLS REF_MM10 REF_HG38
#   BENCH_THREADS(32) BENCH_REPEATS(2)
#   TOOLS=grz,genozip,gtz,cram  DATASETS=...  MODES=fastq_noref,fastq_ref,bam_noref,bam_ref
#   GATE_RATIO_PCT(0.5) GATE_TIME_PCT(15) GATE_MEM_PCT(20)
#   --fair 专用: FAIR_DATASETS FAIR_MODES(default,fast,best)
#                BENCH_FAIR_ROUNDS(5) BENCH_FAIR_ROUNDS_ALT(3)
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

# --fair 专用配置
FAIR_DATASETS=${FAIR_DATASETS:-atac_nextseq,mouse_rnaseq,wgs_aviti,orf,rep_bam,vcf_1m}
FAIR_MODES=${FAIR_MODES:-default,fast,best}
FAIR_ROUNDS=${BENCH_FAIR_ROUNDS:-5}
FAIR_ROUNDS_ALT=${BENCH_FAIR_ROUNDS_ALT:-3}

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
        # bp_1m.vcf 已随 /tmp 清理丢失；此为等价替代：p1_NA12878_sub.vcf.gz
        # （GATK 真实数据、单样本）头部+前 100 万变异行，明文 60,470,190 B。
        vcf_1m)         echo "$BENCH_DIR/vcf_1m.vcf" ;;
        *) return 1 ;;
    esac
}
dataset_type() { case "$1" in rep_bam) echo bam ;; vcf_1m) echo vcf ;; *) echo fastq ;; esac; }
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

# ---------------- --fair：正式公平对比（grz vs genozip） ----------------
# 测量协议见文件头注释与 README.md。CSV 每行一次计时运行：
#   tool,dataset,mode,direction(comp|decomp|integ),round(0=warmup 不入统计),
#   plain_bytes,comp_bytes,ratio,wall_s,user_s,sys_s,rss_mb,integrity,note
FAIR_CSV_HEADER="tool,dataset,mode,direction,round,plain_bytes,comp_bytes,ratio,wall_s,user_s,sys_s,rss_mb,integrity,note"

# grz fast 模式：--fast 旗标 2026-12-15 撤销（非 BAM 默认即 probe-then-fix，有效面仅
# BAM ≤1GiB 且 R2b 判边际）→ grz 不传旗标，配对语义 = "grz 默认 ↔ genozip --fast"
fair_flags_grz() { case "$1" in fast) echo "" ;; best) echo "--best" ;; *) echo "" ;; esac; }
fair_flags_gz()  { case "$1" in fast) echo "--fast" ;; best) echo "--best" ;; *) echo "" ;; esac; }
fair_rounds_for() { case "$1" in default) echo "$FAIR_ROUNDS" ;; *) echo "$FAIR_ROUNDS_ALT" ;; esac; }

# 从 /usr/bin/time -v 日志提取 user/sys/RSS（注意：-v 输出行首有制表符）
fair_parse_tlog() { # $1=tlog -> "user sys rss_mb"
    local u s m
    u=$(sed -n 's/^[[:space:]]*User time (seconds): //p' "$1" 2>/dev/null | head -1)
    s=$(sed -n 's/^[[:space:]]*System time (seconds): //p' "$1" 2>/dev/null | head -1)
    m=$(sed -n 's/^[[:space:]]*Maximum resident set size (kbytes): //p' "$1" 2>/dev/null | head -1)
    echo "${u:-0} ${s:-0} $(( ${m:-0} / 1024 ))"
}

# 单次计时运行：fair_once TOOL DS MODE ROUND(comp|decomp)
fair_once() {
    local tool=$1 ds=$2 mode=$3 round=$4 dir=$5
    local f itype plain w tlog clog
    f=$(dataset_file "$ds"); itype=$(dataset_type "$ds"); plain=$(plain_bytes "$ds")
    w="$FAIR_WORK/${ds}__${mode}__${tool}"
    tlog="$FAIR_WORK/timings/${ds}__${mode}__${tool}__r${round}__${dir}.log"
    clog="$FAIR_WORK/timings/${ds}__${mode}__${tool}__r${round}__${dir}.cmd.log"
    local note="" rc=0 comp=0 t0 t1 wall user sys rss
    t0=$(date +%s.%N)

    if [[ $dir == comp ]]; then
        case "$tool" in
            grz)
                timeout 3600 /usr/bin/time -v -o "$tlog" "$GRZ_BIN" compress "$w/in/$(basename "$f")" \
                    -o "$w/out.grz" -f --threads "$THREADS" $(fair_flags_grz "$mode") >"$clog" 2>&1 || rc=$?
                comp=$(stat -c%s "$w/out.grz" 2>/dev/null || echo 0)
                ;;
            genozip)
                ( cd "$w/in" && timeout 3600 /usr/bin/time -v -o "$tlog" "$GENOZIP_BIN" \
                    --threads "$THREADS" --no-test -f "$(basename "$f")" $(fair_flags_gz "$mode") ) \
                    >"$clog" 2>&1 || rc=$?
                comp=$(find "$w/in" -maxdepth 1 -name "*.genozip" -printf "%s\n" 2>/dev/null | head -1)
                comp=${comp:-0}
                ;;
        esac
        [[ $rc != 0 ]] && note="rc=$rc"
        [[ $comp == 0 ]] && note="${note:+$note; }no-artifact"
    else
        case "$tool" in
            grz)
                local oext=dat extra=""
                case "$itype" in bam) oext=bam ;; vcf) oext=vcf; extra="-p" ;; fastq) oext=fq ;; esac
                timeout 3600 /usr/bin/time -v -o "$tlog" "$GRZ_BIN" decompress "$w/out.grz" \
                    -o "$w/restored.$oext" -f $extra --threads "$THREADS" >"$clog" 2>&1 || rc=$?
                ;;
            genozip)
                # 解压在独立 dz/ 目录：产物拷贝 + genounzip 符号链接
                # （genounzip 把还原物写到 CWD，不能与输入拷贝同目录）
                rm -rf "$w/dz"; mkdir -p "$w/dz"
                ln -sf "$GENOZIP_BIN" "$w/dz/genounzip"
                cp "$w/in/"*.genozip "$w/dz/" 2>/dev/null || note="no-artifact"
                local art; art=$(find "$w/dz" -maxdepth 1 -name "*.genozip" | head -1)
                if [[ -n ${art:-} ]]; then
                    ( cd "$w/dz" && timeout 3600 /usr/bin/time -v -o "$tlog" \
                        ./genounzip --threads "$THREADS" -f "$(basename "$art")" ) >"$clog" 2>&1 || rc=$?
                fi
                ;;
        esac
        [[ $rc != 0 && -z $note ]] && note="rc=$rc"
    fi

    t1=$(date +%s.%N)
    wall=$(python3 -c "print(f'{$t1-$t0:.2f}')")
    read -r user sys rss <<< "$(fair_parse_tlog "$tlog")"
    local ratio="0"
    [[ $comp =~ ^[0-9]+$ && $comp -gt 0 ]] && ratio=$(python3 -c "print(f'{$plain/$comp:.3f}')")
    echo "$tool,$ds,$mode,$dir,$round,$plain,$comp,$ratio,$wall,$user,$sys,$rss,,$note" >> "$RUN_DIR/results_fair.csv"
    echo "  $tool/$ds/$mode r$round $dir: wall=${wall}s cpu=${user}+${sys}s rss=${rss}MB comp=$comp ${note:+[$note]}"
}

# 完好性校验（末轮产物）：fair_integrity TOOL DS MODE
fair_integrity() {
    local tool=$1 ds=$2 mode=$3
    local itype; itype=$(dataset_type "$ds")
    local w="$FAIR_WORK/${ds}__${mode}__${tool}"
    local ok="FAIL" note="" a b
    case "$itype" in
        fastq)
            # 两工具还原物均为 gzip（grz 默认 gzip 输出 / genozip 重建 .fq.gz）
            if [[ $tool == grz ]]; then a_gz="$w/restored.fq"; else
                a_gz=$(find "$w/dz" -maxdepth 1 -type f ! -name "*.genozip" ! -name genounzip | head -1); fi
            if [[ -n ${a_gz:-} && -f $a_gz ]]; then
                a=$(gunzip -c "$a_gz" 2>/dev/null | md5sum | cut -d' ' -f1)
                b=${ORIG_MD5[$ds]:-}
                [[ -n $a && $a == "$b" ]] && ok=PASS || note="a=${a:0:8} b=${b:0:8}"
            else note="no-restored"; fi
            ;;
        vcf)
            if [[ $tool == grz ]]; then b_file="$w/restored.vcf"; else
                b_file=$(find "$w/dz" -maxdepth 1 -type f ! -name "*.genozip" ! -name genounzip | head -1); fi
            if [[ -n ${b_file:-} && -f $b_file ]]; then
                a=$(md5sum "$b_file" | cut -d' ' -f1); b=${ORIG_MD5[$ds]:-}
                [[ -n $a && $a == "$b" ]] && ok=PASS || note="a=${a:0:8} b=${b:0:8}"
            else note="no-restored"; fi
            ;;
        bam)
            if [[ $tool == grz ]]; then b_file="$w/restored.bam"; else
                b_file=$(find "$w/dz" -maxdepth 1 -type f ! -name "*.genozip" ! -name genounzip | head -1); fi
            if [[ -n ${b_file:-} && -f $b_file ]]; then
                a=$("$SAMTOOLS" view "$b_file" 2>/dev/null | md5sum | cut -d' ' -f1)
                b=${ORIG_MD5[$ds]:-}
                [[ -n $a && $a == "$b" ]] && ok=PASS || note="a=${a:0:8} b=${b:0:8}"
            else note="no-restored"; fi
            ;;
    esac
    echo "$tool,$ds,$mode,integ,0,,,,,,,,$ok,$note" >> "$RUN_DIR/results_fair.csv"
    echo "  $tool/$ds/$mode integrity=$ok ${note:+[$note]}"
}

# 汇总：中位数/均值/极差 + grz vs genozip 百分比差
fair_summary() {
    python3 - "$RUN_DIR" "$FAIR_DS_TYPES" <<'PYEOF'
import csv, sys, os, statistics as st
run = sys.argv[1]
ds_types = dict(kv.split(":") for kv in sys.argv[2].split(",") if kv)
rows = list(csv.DictReader(open(f"{run}/results_fair.csv")))
def fnum(x, d=0.0):
    try: return float(x)
    except (TypeError, ValueError): return d
timed = [r for r in rows if r["direction"] in ("comp", "decomp") and int(fnum(r["round"])) >= 1]
integ = {(r["tool"], r["dataset"], r["mode"]): r for r in rows if r["direction"] == "integ"}
cells = {}
for r in timed:
    k = (r["dataset"], r["mode"], r["tool"], r["direction"])
    cells.setdefault(k, []).append(r)
def med(vals): return st.median(vals) if vals else 0.0
def rng(vals): return (min(vals), max(vals)) if vals else (0.0, 0.0)
ds_order, mode_order = [], []
for r in rows:
    if r["dataset"] not in ds_order: ds_order.append(r["dataset"])
    if r["mode"] not in mode_order: mode_order.append(r["mode"])
out = []
out.append(f"# fair summary {os.path.basename(run)}\n")
for mode in mode_order:
    out.append(f"\n## 档位对：mode={mode}\n")
    out.append("| 数据集 | 工具 | 压缩 wall 中位[min–max]s | 压缩 CPU 中位s | 压缩 RSS 中位MB | 解压 wall 中位s | 解压 RSS 中位MB | 体积中位B | 比率 | 吞吐 MB/s | 完好性 |")
    out.append("|---|---|---:|---:|---:|---:|---:|---:|---:|---:|---|")
    for ds in ds_order:
        for tool in ("grz", "genozip"):
            c = cells.get((ds, mode, tool, "comp"), [])
            d = cells.get((ds, mode, tool, "decomp"), [])
            if not c: continue
            walls = [fnum(r["wall_s"]) for r in c]; cpus = [fnum(r["user_s"])+fnum(r["sys_s"]) for r in c]
            rsss = [fnum(r["rss_mb"]) for r in c]; sizes = [fnum(r["comp_bytes"]) for r in c]
            ratios = [fnum(r["ratio"]) for r in c]; plains = [fnum(r["plain_bytes"]) for r in c]
            dwalls = [fnum(r["wall_s"]) for r in d]; drsss = [fnum(r["rss_mb"]) for r in d]
            lo, hi = rng(walls)
            integ_r = integ.get((tool, ds, mode))
            ig = integ_r["integrity"] if integ_r else "?"
            thr = (plains[0]/med(walls)/1e6) if walls and med(walls) > 0 else 0
            out.append(f"| {ds} | {tool} | {med(walls):.2f} [{lo:.2f}–{hi:.2f}] | {med(cpus):.2f} | {med(rsss):.0f} | "
                       f"{med(dwalls):.2f} | {med(drsss):.0f} | {med(sizes):.0f} | {med(ratios):.2f}x | {thr:.1f} | {ig} |")
    # grz vs genozip 百分比差（正 = grz 数值更大：时间/内存/体积更差；比率正 = grz 更好）
    out.append("\n**grz 相对 genozip 差异%**（正=更慢/更耗内存/更大；比率行正=更好）：\n")
    out.append("| 数据集 | 压缩wall | 压缩CPU | 压缩RSS | 解压wall | 解压RSS | 体积 | 比率 |")
    out.append("|---|---:|---:|---:|---:|---:|---:|---:|")
    for ds in ds_order:
        g = cells.get((ds, mode, "grz", "comp"), []); z = cells.get((ds, mode, "genozip", "comp"), [])
        gd = cells.get((ds, mode, "grz", "decomp"), []); zd = cells.get((ds, mode, "genozip", "decomp"), [])
        if not g or not z: continue
        def pct(gv, zv): return f"{(gv-zv)/zv*100:+.1f}%" if zv else "n/a"
        gw = med([fnum(r["wall_s"]) for r in g]); zw = med([fnum(r["wall_s"]) for r in z])
        gc = med([fnum(r["user_s"])+fnum(r["sys_s"]) for r in g]); zc = med([fnum(r["user_s"])+fnum(r["sys_s"]) for r in z])
        gr = med([fnum(r["rss_mb"]) for r in g]); zr = med([fnum(r["rss_mb"]) for r in z])
        gs = med([fnum(r["comp_bytes"]) for r in g]); zs = med([fnum(r["comp_bytes"]) for r in z])
        grt = med([fnum(r["ratio"]) for r in g]); zrt = med([fnum(r["ratio"]) for r in z])
        gdw = med([fnum(r["wall_s"]) for r in gd]); zdw = med([fnum(r["wall_s"]) for r in zd])
        gdr = med([fnum(r["rss_mb"]) for r in gd]); zdr = med([fnum(r["rss_mb"]) for r in zd])
        out.append(f"| {ds} | {pct(gw,zw)} | {pct(gc,zc)} | {pct(gr,zr)} | {pct(gdw,zdw)} | {pct(gdr,zdr)} | {pct(gs,zs)} | {pct(grt,zrt)} |")
# 扩展性表：FASTQ 系列按明文规模（default 档）
fq = [ds for ds in ds_order if ds_types.get(ds) == "fastq"]
out.append("\n## 内存/耗时随文件规模扩展（default 档，中位数）\n")
out.append("| 数据集 | 明文MB | grz wall s | grz RSS MB | genozip wall s | genozip RSS MB |")
out.append("|---|---:|---:|---:|---:|---:|")
def plain_of(ds):
    for r in rows:
        if r["dataset"] == ds and fnum(r["plain_bytes"]) > 0: return fnum(r["plain_bytes"])
    return 0
for ds in sorted(fq, key=plain_of):
    g = cells.get((ds, "default", "grz", "comp"), []); z = cells.get((ds, "default", "genozip", "comp"), [])
    if not g or not z: continue
    out.append(f"| {ds} | {plain_of(ds)/1e6:.1f} | {med([fnum(r['wall_s']) for r in g]):.2f} | {med([fnum(r['rss_mb']) for r in g]):.0f} | "
               f"{med([fnum(r['wall_s']) for r in z]):.2f} | {med([fnum(r['rss_mb']) for r in z]):.0f} |")
# 完好性汇总
n_pass = sum(1 for r in integ.values() if r["integrity"] == "PASS")
out.append(f"\n完好性: {n_pass}/{len(integ)} PASS")
if n_pass != len(integ):
    for k, r in integ.items():
        if r["integrity"] != "PASS": out.append(f"- FAIL: {k} {r['note']}")
txt = "\n".join(out)
with open(f"{run}/summary_fair.md", "w") as fh: fh.write(txt + "\n")
print(txt)
PYEOF
}

run_fair() {
    FAIR_WORK="$RUN_DIR/work"
    mkdir -p "$FAIR_WORK/timings"
    echo "$FAIR_CSV_HEADER" > "$RUN_DIR/results_fair.csv"
    # 数据集类型映射（传给汇总 python）
    FAIR_DS_TYPES=""
    for ds in ${FAIR_DATASETS//,/ }; do
        [[ -n $FAIR_DS_TYPES ]] && FAIR_DS_TYPES="$FAIR_DS_TYPES,"
        FAIR_DS_TYPES="$FAIR_DS_TYPES$ds:$(dataset_type "$ds")"
    done
    declare -A ORIG_MD5
    for ds in ${FAIR_DATASETS//,/ }; do
        f=$(dataset_file "$ds") || { echo "未知数据集: $ds"; continue; }
        [[ -f $f ]] || { echo "SKIP $ds 文件不存在: $f"; continue; }
        itype=$(dataset_type "$ds")
        plain=$(plain_bytes "$ds")
        echo "== $ds ($itype, 明文 $plain B) =="
        case "$itype" in
            fastq) ORIG_MD5[$ds]=$(zcat "$f" | md5sum | cut -d' ' -f1) ;;
            vcf)   ORIG_MD5[$ds]=$(md5sum "$f" | cut -d' ' -f1) ;;
            bam)   ORIG_MD5[$ds]=$("$SAMTOOLS" view "$f" 2>/dev/null | md5sum | cut -d' ' -f1) ;;
        esac
        for mode in ${FAIR_MODES//,/ }; do
            R=$(fair_rounds_for "$mode")
            echo "-- mode=$mode rounds=$R (+1 warmup) --"
            for tool in grz genozip; do
                w="$FAIR_WORK/${ds}__${mode}__${tool}"
                rm -rf "$w"; mkdir -p "$w/in"
                cp "$f" "$w/in/"
            done
            # warm-up（round=0：预热页缓存/CPU 频率，不入统计）
            for tool in grz genozip; do
                fair_once "$tool" "$ds" "$mode" 0 comp
                fair_once "$tool" "$ds" "$mode" 0 decomp
            done
            # 计时轮：轮内两工具交替（奇数轮 grz 先，偶数轮反序），抵消负载漂移
            for ((r=1; r<=R; r++)); do
                if (( r % 2 == 1 )); then order="grz genozip"; else order="genozip grz"; fi
                for tool in $order; do
                    fair_once "$tool" "$ds" "$mode" "$r" comp
                    fair_once "$tool" "$ds" "$mode" "$r" decomp
                done
            done
            for tool in grz genozip; do fair_integrity "$tool" "$ds" "$mode"; done
            # 清理大文件（保留压缩产物与计时日志供复查）
            for tool in grz genozip; do
                w="$FAIR_WORK/${ds}__${mode}__${tool}"
                rm -rf "$w/in" "$w/dz" "$w/restored."* 2>/dev/null
            done
        done
    done
    fair_summary
}

# ---------------- 主流程 ----------------
MODE=""
case "${1:-}" in
    --smoke) MODE="smoke"; DATASETS="atac_hiseq"; REPEATS=1; MODES="fastq_noref" ;;
    --full)  MODE="full" ;;
    --gate)  MODE="gate" ;;
    --save-baseline) MODE="save" ;;
    --list)  MODE="list" ;;
    --fair)  MODE="fair"; DATASETS="$FAIR_DATASETS" ;;
    *) echo "用法: bench.sh --smoke|--full|--gate|--save-baseline|--list|--fair"; exit 2 ;;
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

# --fair：正式公平对比（双向计时/多轮中位/交替执行），跑完即退出
if [[ $MODE == fair ]]; then
    {
        echo "fair modes=$FAIR_MODES rounds(default)=${FAIR_ROUNDS} rounds(fast/best)=${FAIR_ROUNDS_ALT} warmup=1"
        echo "rustc: $(rustc --version 2>/dev/null)"
        echo "cargo: $(cargo --version 2>/dev/null)"
        echo "git: $(git -C "$REPO" rev-parse --short HEAD 2>/dev/null)"
        echo "loadavg(start): $(cat /proc/loadavg)"
        echo "note: 无硬性内存上限（同机运行），峰值 RSS 经 /usr/bin/time -v 实测"
        echo "note: genozip 压缩带 --no-test（计时与验证分离；grz 默认亦不解压自检）"
        echo "note: vcf_1m 为 bp_1m.vcf 的等价替代（数据集注册表注释）"
    } >> "$RUN_DIR/manifest.txt"
    run_fair
    echo "loadavg(end): $(cat /proc/loadavg)" >> "$RUN_DIR/manifest.txt"
    echo "== 完成: $RUN_DIR =="
    exit 0
fi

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
