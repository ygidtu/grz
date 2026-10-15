#!/usr/bin/env bash
# reference(ART) 量化基准：对比 SAM 在“无参考”与“有参考差分”下的
# 容器大小 / 压缩率 / 解压耗时 / 峰值内存 / SEQ 段字节。
# 用法: scripts/ref_bench.sh [outdir] [reads] [read_len]
set -euo pipefail
cd "$(dirname "$0")/.."
OUT="${1:-/tmp/genozip-rs-refbench}"
READS="${2:-20000}"
READLEN="${3:-100}"
BIN="target/release/gz"

cargo build --release -q
mkdir -p "$OUT"

# 造参考 + 读段完全来自参考的 SAM（凸显 ART 差分收益；参考用伪随机碱基使普通 SEQ 列难压缩）
python3 - "$OUT" "$READS" "$READLEN" <<'PY'
import random, sys
out, reads, rl = sys.argv[1], int(sys.argv[2]), int(sys.argv[3])
random.seed(20261015)
ref = ''.join(random.choice('ACGT') for _ in range(reads * rl + 1000))
with open(f"{out}/ref.fa", "w") as f:
    f.write(">chr1\n")
    for i in range(0, len(ref), 60):
        f.write(ref[i:i+60] + "\n")
L = ["@HD\tVN:1.6\tSO:coordinate", "@SQ\tSN:chr1\tLN:%d" % len(ref)]
for i in range(reads):
    p = i * rl + 1
    s = ref[p-1:p-1+rl]
    q = 'I' * rl
    L.append(f"read_{i}\t0\tchr1\t{p}\t60\t{rl}M\t*\t0\t0\t{s}\t{q}\tNM:i:0")
open(f"{out}/sample.sam", "w").write("\n".join(L) + "\n")
PY

run() { local label="$1"; shift; echo "---- $label ----"; /usr/bin/time -v "$@" 2>&1 | grep -E '已压缩|Elapsed|Maximum resident' || true; }

echo "样本: $READS reads x $READLEN bp（读段取自参考）"
run "SAM plain  compress" "$BIN" compress "$OUT/sample.sam" -o "$OUT/plain.grz" --compressor flate --level 3 -f
run "SAM ART    compress" "$BIN" compress "$OUT/sample.sam" --reference "$OUT/ref.fa" -o "$OUT/art.grz" --compressor flate --level 3 -f
sz_p=$(stat -c%s "$OUT/plain.grz"); sz_a=$(stat -c%s "$OUT/art.grz")
awk "BEGIN{printf \"容器大小: plain=%d  art=%d  缩小 %.1f%%\n\", $sz_p, $sz_a, (1-$sz_a/$sz_p)*100}"

run "SAM plain  decompress" "$BIN" decompress "$OUT/plain.grz" -p -o "$OUT/o_plain.sam" -f
run "SAM ART    decompress" "$BIN" decompress "$OUT/art.grz" --reference "$OUT/ref.fa" -p -o "$OUT/o_art.sam" -f
if cmp -s "$OUT/sample.sam" "$OUT/o_art.sam"; then echo "  ART 解压字节级一致 OK"; else echo "  ART 解压不一致 FAIL"; fi

echo "SEQ section 对比 (kind=40, recon -> comp):"
echo "  plain:"; "$BIN" info "$OUT/plain.grz" | grep -E '^  #40' || true
echo "  art  :"; "$BIN" info "$OUT/art.grz" | grep -E '^  #40' || true
echo "平台: $(uname -srm)"
