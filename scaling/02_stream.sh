#!/usr/bin/env bash
set -euo pipefail
OUT="$(pwd)/${1:-results}"
mkdir -p "$OUT" build
if [ ! -f build/stream.c ]; then
  curl -sSL -o build/stream.c https://www.cs.virginia.edu/stream/FTP/Code/stream.c
fi
gcc -O3 -march=native -fopenmp -mcmodel=medium -DSTREAM_ARRAY_SIZE=100000000 -DNTIMES=20 \
    build/stream.c -o build/stream
NP=$(nproc)
CSV="$OUT/stream.csv"
echo "threads,copy_gbs,scale_gbs,add_gbs,triad_gbs" > "$CSV"
for t in 1 2 4 6 8 12 16 20 24 32; do
  [ "$t" -le "$NP" ] || continue
  r=$(OMP_NUM_THREADS=$t ./build/stream)
  get() { echo "$r" | awk -v k="$1:" '$1==k {printf "%.2f", $2/1000}'; }
  echo "$t,$(get Copy),$(get Scale),$(get Add),$(get Triad)" | tee -a "$CSV"
done
