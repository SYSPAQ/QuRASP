#!/usr/bin/env bash
set -uo pipefail
OUT="${1:-results}"
mkdir -p "$OUT"
{
  echo "date: $(date -Iseconds)"
  echo "kernel: $(uname -sr)"
  if grep -qi microsoft /proc/version 2>/dev/null; then echo "environment: WSL2"; else echo "environment: native Linux"; fi
  echo "nproc: $(nproc)"
  free -g | awk '/Mem:/ {print "memory_gb: " $2}'
  echo "rustc: $(rustc --version 2>/dev/null)"
  echo "gcc: $(gcc --version 2>/dev/null | head -1)"
  python3 -c "import qiskit, qiskit_aer; print('qiskit:', qiskit.__version__, 'aer:', qiskit_aer.__version__)" 2>/dev/null
  echo
  lscpu
  echo
  lscpu -e=CPU,CORE,SOCKET,NODE,MAXMHZ 2>/dev/null
} | tee "$OUT/machine.txt"
