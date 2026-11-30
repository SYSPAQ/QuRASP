#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")/../.."
cargo run --release --quiet --example test_run > cpc/test_run/output.txt
awk -v tol=1e-8 '
  NR == FNR { ref[FNR] = $0; nref = FNR; next }
  {
    n = split(ref[FNR], a, /[ \t]+/); m = split($0, b, /[ \t]+/)
    if (n != m) { printf "line %d differs:\n  expected: %s\n  got:      %s\n", FNR, ref[FNR], $0; bad++; next }
    for (i = 1; i <= n; i++) {
      if (a[i] == b[i]) continue
      x = a[i]; y = b[i]; sub(/i$/, "", x); sub(/i$/, "", y)
      if (x ~ /^[-+]?[0-9.]+$/ && y ~ /^[-+]?[0-9.]+$/ && (x - y < tol && y - x < tol)) continue
      printf "line %d differs:\n  expected: %s\n  got:      %s\n", FNR, ref[FNR], $0; bad++; break
    }
    nout = FNR
  }
  END {
    if (nout != nref) { printf "expected %d lines, got %d\n", nref, nout; bad++ }
    if (bad) { print "TEST RUN FAILED"; exit 1 }
    print "TEST RUN PASSED: output matches cpc/test_run/expected_output.txt"
  }' cpc/test_run/expected_output.txt cpc/test_run/output.txt
