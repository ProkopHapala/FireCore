#!/bin/bash
# Minimal MMFF ASAN test — numpy only, no matplotlib.
set -e
wd=$(pwd)
cd "$(dirname "$0")"
ln -sfn ../../cpp/common_resources data 2>/dev/null || true

BUILD_MODE="${1:-asan}"   # asan | opt
SKIP_FULL="${2:-}"        # pass "skip-full" to skip 162x162 Hessian

cd ../../cpp
if [ "$BUILD_MODE" = "asan" ]; then
  ln -sfn Build-asan Build
else
  ln -sfn Build-opt Build
fi
cd Build
echo "=== Build: $(readlink -f .) ==="
cmake --build . --target DynamicOpt MMFF_lib

cd "$wd"
ncpu=$(($(nproc) - 1))
export OMP_NUM_THREADS=$ncpu

EXTRA_ARGS=""
if [ "$SKIP_FULL" = "skip-full" ]; then
  EXTRA_ARGS="--skip-full-hessian"
fi

if [ "$BUILD_MODE" = "asan" ]; then
  export LD_PRELOAD=$(g++ -print-file-name=libasan.so)
  export ASAN_OPTIONS=detect_leaks=0:halt_on_error=1:symbolize=1
  export LSAN_OPTIONS=detect_leaks=0
  echo "=== ASAN run LD_PRELOAD=$LD_PRELOAD ==="
else
  unset LD_PRELOAD ASAN_OPTIONS LSAN_OPTIONS
  echo "=== OPT run (no ASAN) ==="
  nm -D ../../cpp/Build/libs/Molecular/libMMFF_lib.so | grep -i asan && echo "WARNING: asan symbols in opt lib!" || true
fi

ALL_ARGS="--all"
if [ "$SKIP_FULL" = "skip-full" ]; then
  ALL_ARGS="--all --skip-full"
fi
python3 test_asan_minimal.py $ALL_ARGS
