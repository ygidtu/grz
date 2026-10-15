#!/usr/bin/env bash
# 一键运行 criterion 基准（生成 HTML 报告于 target/criterion）。
set -euo pipefail
cd "$(dirname "$0")/.."
echo "运行 criterion 基准（完整规模较慢；加 --quick 更快）..."
cargo bench --bench genomics -- "$@"
