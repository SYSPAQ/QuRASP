#!/usr/bin/env bash
set -euo pipefail
REPO="${QURASP_DIR:-$HOME/QuRASP}"
OUT="$(pwd)/${1:-results}"
mkdir -p "$OUT"
NP=$(nproc)
THREADS=""
for t in 1 2 4 6 8 12 16 20 24 32; do
  if [ "$t" -le "$NP" ]; then THREADS="${THREADS:+$THREADS,}$t"; fi
done
case ",$THREADS," in *",$NP,"*) ;; *) THREADS="$THREADS,$NP" ;; esac
REP=(--repeats 3 --warmup 1)
CSV="$OUT/qurasp_scaling.csv"
LOG="$OUT/qurasp_scaling.log"

cd "$REPO"
cargo build --release --bin paper_bench_full
EXE=./target/release/paper_bench_full
run() { echo "== $*" | tee -a "$LOG"; "$EXE" "$@" "${REP[@]}" --csv "$CSV" | tee -a "$LOG"; }

echo "threads: $THREADS" | tee -a "$LOG"
for c in qft hea; do
  run -r statevector --circuit "$c" --qubits 24,26,28 --threads "$THREADS"
done
run -r statevector --circuit rqc --qubits 28 --threads "$THREADS"
run -r statevector --circuit qft --qubits 24,26 --threads "$THREADS" --no-fusion
run -r statevector --circuit qft --qubits 14,16,18,20,22 --threads "1,$NP"
echo "done: $CSV" | tee -a "$LOG"
