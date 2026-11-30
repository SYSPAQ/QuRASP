#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
QUICK=(); [ "${1:-}" = "--quick" ] && QUICK=(--quick)
cargo build --release --bin paper_export_qasm
D=$(ls -d bench_results_paper_full/*/ 2>/dev/null | tail -1)
[ -n "$D" ] || { D="bench_results_paper_full/aer_only_$(date +%Y-%m-%d_%H-%M)/"; mkdir -p "$D"; }
./target/release/paper_export_qasm "${D}paper_qasm" "${QUICK[@]}"
PY=$(command -v python3 || command -v python)
QCSV=(); [ -f "${D}paper_benchmarks.csv" ] && QCSV=(--qurasp-csv "${D}paper_benchmarks.csv")
"$PY" paper_bench/aer_paper_bench.py "${D}paper_qasm" "${QCSV[@]}" --out "${D}aer_paper" "${QUICK[@]}" 2>&1 | tee "${D}aer_paper_log.txt"
echo "Done: ${D}aer_paper.md"
