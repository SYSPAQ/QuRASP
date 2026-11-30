#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
echo "Building (release, CPU only)..."
cargo build --release --bin paper_bench_full --bin paper_fidelity_full
EXE=./target/release/paper_bench_full
FID=./target/release/paper_fidelity_full
OUT="bench_results_paper_full/$(date +%Y-%m-%d_%H-%M)"
mkdir -p "$OUT"
CSV="$OUT/paper_benchmarks.csv"; LOG="$OUT/log.txt"
if [ "${1:-}" = "--quick" ]; then
  SV_Q="10,12,14,16"; SV_BIG=16; DM_Q="2,4,6"; DM_BIG=6; THR_Q=14; THR_L="1,2"; REP=(--repeats 1 --warmup 0)
else
    SV_Q="10,12,14,16,18,20,22,24,26,28"; SV_BIG=28; DM_Q="2,4,6,8,10,12"; DM_BIG=12; THR_Q=20; THR_L="1,2,4,8,16,22"; REP=(--repeats 5 --warmup 1)
fi
log() { echo "$*" | tee -a "$LOG"; }
run() { local label="$1"; shift; log "== $label"; "$EXE" "$@" "${REP[@]}" --csv "$CSV" | tee -a "$LOG"; }

{
  echo "Machine: $(grep -m1 'model name' /proc/cpuinfo 2>/dev/null | cut -d: -f2- | xargs), $(nproc) threads, $(free -g 2>/dev/null | awk '/Mem:/ {print $2 " GB RAM"}')"
  echo "Kernel: $(uname -sr); rustc: $(rustc --version)"
} | tee -a "$LOG"

log "== Table 3: fidelity"
"$FID" "$OUT/fidelity_export.jsonl" 0.001 | tail -1 | tee -a "$LOG"
PY=$(command -v python3 || command -v python || true)
if [ -n "$PY" ]; then
  "$PY" paper_bench/compare_fidelity.py "$OUT/fidelity_export.jsonl" --csv "$OUT/fidelity_results.csv" 2>&1 | tail -8 | tee -a "$LOG" \
    || log "Fidelity comparison failed (pip install qiskit qiskit-aer, then: python paper_bench/compare_fidelity.py $OUT/fidelity_export.jsonl)"
fi

for c in qft hea; do run "Statevector scaling: $c" -r statevector --circuit "$c" --qubits "$SV_Q"; done
for c in rqc ghz micro1q micro2q; do run "Statevector workload at $SV_BIG qubits: $c" -r statevector --circuit "$c" --qubits "$SV_BIG"; done
run "Optimization effect: qft, no optimizer, no fusion" -r statevector --circuit qft --qubits "$SV_Q" --no-opt --no-fusion
run "Optimization effect: qft, optimizer only (no fusion)" -r statevector --circuit qft --qubits "$SV_Q" --no-fusion
run "Density matrix scaling, noiseless: qft" -r density_matrix --circuit qft --qubits "$DM_Q"
run "Density matrix scaling, noisy: qft" -r density_matrix --circuit qft --qubits "$DM_Q" --noise depolarizing --noise-rate 0.001
run "Density matrix workloads at $DM_BIG qubits" -r density_matrix --circuit all --qubits "$DM_BIG"
run "Thread scaling: qft" -r statevector --circuit qft --qubits "$THR_Q" --threads "$THR_L"

if [ -n "$PY" ]; then
  "$PY" paper_bench/make_paper_tables.py "$CSV" ${OUT}/fidelity_results.csv > "$OUT/paper_tables.md" 2>>"$LOG" \
    && log "Tables: $OUT/paper_tables.md"
fi
log ""; log "Done. Results in $OUT"
