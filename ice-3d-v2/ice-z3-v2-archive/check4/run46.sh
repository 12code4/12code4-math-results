#!/bin/bash
# Exact recheck of the builder's 4x6 vectors, all sectors p = 0..12 (13..24 by complement).
# Usage: bash run46.sh [dir-with-v_p*.bin]   (default /mnt/project-files/ice-z3/run46)
set -euo pipefail
D=${1:-/mnt/project-files/ice-z3/run46}
cd "$(dirname "$0")"
mkdir -p out46
gcc -O2 -march=native -fopenmp -Wno-unused-function -o tw_omp tw.c -lm
export OMP_NUM_THREADS=${OMP_NUM_THREADS:-4}
{ echo "=== $(date -u) host=$(hostname) cpus=$(nproc) threads=$OMP_NUM_THREADS commit=$(git rev-parse --short HEAD) tw.c sha256=$(sha256sum tw.c|cut -c1-16)"
  for p in $(seq 0 12); do
    sha=$(sha256sum "$D/v_p$p.bin" | cut -c1-16)
    echo "-- p=$p v_p$p.bin sha256=$sha"
    /usr/bin/time -f "   wall=%es maxrss=%MkB" ./tw_omp cert 4 6 $p "$D/v_p$p.bin" out46/p$p 2>&1
  done
  python3 finalize.py 24 $(for p in $(seq 0 12); do echo out46/p$p.cand; done)
  echo "=== done $(date -u)"; } 2>&1 | tee out46/run.log
