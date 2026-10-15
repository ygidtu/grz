#!/usr/bin/env bash
# 端到端性能报告：生成可复现样本 -> 压缩/解压四格式 -> 采集大小/耗时/吞吐/峰值内存。
# 用法: scripts/perf_report.sh [outdir] [threads]
set -euo pipefail
cd "$(dirname "$0")/.."
OUT="${1:-/tmp/genozip-rs-perf}"
THREADS="${2:-$(nproc 2>/dev/null || echo 4)}"
BIN="target/release/gz"

cargo build --release -q
mkdir -p "$OUT"
cargo run --release -q --example gen_data -- "$OUT" 20261014

run() { # label, cmd...
  local label="$1"; shift
  echo "---- $label ----"
  /usr/bin/time -v "$@" 2>&1 | grep -E '已压缩|Elapsed|Maximum resident' || true
}

for f in sample.vcf sample.fq sample.sam sample.bam; do
  inp="$OUT/$f"
  [ -f "$inp" ] || continue
  run "compress $f (threads=$THREADS)" "$BIN" compress "$inp" --threads "$THREADS" -f
  run "decompress $f" "$BIN" decompress "$inp.grz" -o "$OUT/out_$f" -f
  "$BIN" verify "$inp.grz" || true
  # 文本格式字节级比对；BAM 语义比对（经 samtools 若可用）
  case "$f" in
    *.bam)
      if command -v samtools >/dev/null 2>&1; then
        if diff <(samtools view "$inp") <(samtools view "$OUT/out_$f") >/dev/null; then
          echo "  BAM 语义一致 OK"; else echo "  BAM 语义不一致 FAIL"; fi
      else echo "  (无 samtools，跳过 BAM 语义比对)"; fi ;;
    *)
      if cmp -s "$inp" "$OUT/out_$f"; then echo "  字节级一致 OK"; else echo "  字节级不一致 FAIL"; fi ;;
  esac
done

echo "平台: $(uname -srm)  线程: $THREADS"
