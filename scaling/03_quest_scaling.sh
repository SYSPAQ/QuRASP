#!/usr/bin/env bash
set -euo pipefail
REPO="${QURASP_DIR:-$HOME/QuRASP}"
OUT="$(pwd)/${1:-results}"
mkdir -p "$OUT"
BIN="$REPO/compare/quest/bin/quest_bench_cpu"
QASM="$REPO/paper_qasm"
[ -x "$BIN" ] || { echo "Build QuEST first: bash $REPO/compare/build_quest.sh"; exit 1; }
if [ ! -f "$QASM/qft_28.qasm" ]; then
  (cd "$REPO" && cargo run --release --quiet --bin paper_export_qasm -- "$QASM")
fi
NP=$(nproc)
CSV="$OUT/quest_scaling.csv"
[ -f "$CSV" ] || echo "circuit,num_qubits,num_threads,min_time_ms" > "$CSV"
for c in qft hea; do
  for n in 24 26 28; do
    for t in 1 2 4 6 8 12 16 20 24 32 "$NP"; do
      [ "$t" -le "$NP" ] || continue
      grep -q "^$c,$n,$t," "$CSV" && continue
      raw=$(OMP_NUM_THREADS=$t "$BIN" "$QASM/${c}_${n}.qasm" sv cpu 3 0 0 0 - 2>&1) || { echo "QuEST failed for $c $n qubits, $t threads:"; echo "$raw"; exit 1; }
      s=$(echo "$raw" | awk '/^time/ {print $2}')
      ms=$(awk -v s="$s" 'BEGIN {printf "%.3f", s*1000}')
      echo "$c,$n,$t,$ms" | tee -a "$CSV"
    done
  done
done
