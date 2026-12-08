#!/usr/bin/env bash
# 24-qubit QFT with 16 threads pinned to the performance cores, with 23 threads and with 24 threads.
# PCORES lists the logical CPUs of the performance cores (0-15 on the i9-12900F; check machine.txt).
set -euo pipefail
REPO="${QURASP_DIR:-$HOME/QuRASP}"
OUT="$(pwd)/${1:-results}"
PCORES="${PCORES:-0-15}"
mkdir -p "$OUT"
BIN="$REPO/compare/quest/bin/quest_bench_cpu"
QASM="$REPO/paper_qasm/qft_24.qasm"
CSV="$OUT/thread_penalty.csv"
echo "sim,config,ms" > "$CSV"

(cd "$REPO" && cargo build --release --quiet --bin paper_bench_full)
QR="$REPO/target/release/paper_bench_full"

quest() { local s; s=$(OMP_NUM_THREADS=$2 $1 "$BIN" "$QASM" sv cpu 3 0 0 0 - | awk '/^time/ {print $2}'); awk -v s="$s" 'BEGIN {printf "%.1f", s*1000}'; }
aer() {
  $1 python3 - "$QASM" "$2" <<'PY'
import sys
from qiskit import QuantumCircuit, transpile
from qiskit_aer import AerSimulator
qc = QuantumCircuit.from_qasm_file(sys.argv[1]); qc.remove_final_measurements(); qc.measure_all()
sim = AerSimulator(method="statevector", max_parallel_threads=int(sys.argv[2]),
                   max_parallel_experiments=1, max_parallel_shots=1)
tqc = transpile(qc, sim, optimization_level=0); sim.run(tqc, shots=1).result()
print(f"{min(sim.run(tqc, shots=1).result().results[0].time_taken for _ in range(3)) * 1e3:.1f}")
PY
}

for cfg in 16P 23 24; do
  if [ "$cfg" = 16P ]; then pin="taskset -c $PCORES"; t=16; else pin=""; t=$cfg; fi
  echo "QuEST,$cfg,$(quest "$pin" $t)" | tee -a "$CSV"
  echo "Aer,$cfg,$(aer "$pin" $t)" | tee -a "$CSV"
  $pin "$QR" -r statevector --circuit qft --qubits 24 --threads $t --repeats 3 --warmup 1 \
      --csv "$OUT/thread_penalty_qurasp.csv" > /dev/null
  ms=$(tail -1 "$OUT/thread_penalty_qurasp.csv" | awk -F, '{print $15}')
  echo "QuRASP,$cfg,$ms" | tee -a "$CSV"
done
echo "done: $CSV"
