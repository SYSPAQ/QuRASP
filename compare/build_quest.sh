#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
TAG="${QUEST_TAG:-v4.2.0}"
DIR=quest
mkdir -p "$DIR/bin"
for tool in git cmake; do
  command -v "$tool" >/dev/null || { echo "$tool is not installed (sudo apt install $tool)"; exit 1; }
done
if [ ! -d "$DIR/QuEST" ]; then
  echo "Downloading QuEST $TAG..."
  git clone --quiet --depth 1 --branch "$TAG" https://github.com/QuEST-Kit/QuEST.git "$DIR/QuEST"
fi
SRC="$(pwd)/quest_bench.cpp"
JOBS=$(nproc 2>/dev/null || echo 4)

echo "Building QuEST (CPU, OpenMP, double precision)..."
cmake -S "$DIR/QuEST" -B "$DIR/build_cpu" -DCMAKE_BUILD_TYPE=Release -DFLOAT_PRECISION=2 \
      -DENABLE_MULTITHREADING=ON -DENABLE_CUDA=OFF \
      -DUSER_SOURCE="$SRC" -DOUTPUT_EXE=quest_bench_cpu > "$DIR/build_cpu.log" 2>&1
cmake --build "$DIR/build_cpu" --parallel "$JOBS" >> "$DIR/build_cpu.log" 2>&1 \
  || { echo "QuEST CPU build failed, see compare/$DIR/build_cpu.log"; exit 1; }
cp "$(find "$DIR/build_cpu" -type f -name quest_bench_cpu | head -1)" "$DIR/bin/"
echo "  compare/$DIR/bin/quest_bench_cpu"
