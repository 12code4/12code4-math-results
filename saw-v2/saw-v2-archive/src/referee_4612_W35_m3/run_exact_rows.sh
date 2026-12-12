#!/usr/bin/env bash
# Referee 4.6.12 W = 35 (machine 3, 2026-11-28): recompute every CERT row W <= 31 of round 2 by the exact path
# (tm_build + eval_cert, no --lean/--lean2), one start class at a time, 1 thread, nice 19 (run1.sh), ulimit -v 5 GB.
# Usage (from the worktree root, after building build/bper6): run_exact_rows.sh "CLASSES"
set -u
O=problems/saw/results/referee_4612_W35_m3/rows
mkdir -p $O
for i in $1; do
  avail=$(free -g | awk '/^Mem:/{print $7}')
  if [ "$avail" -lt 7 ]; then echo "class $i: only ${avail} GB available, stop" >> $O/exact_skipped.txt; exit 1; fi
  OMP_NUM_THREADS=1 problems/saw/src/arch_m3/run1.sh 5000000 $O/exact_W31_p2_start$i.txt build/bper6 \
    problems/saw/src/lattices/4-6-12.lat 1 1 1 -1 --threads 1 --starts $i --topskip $i --cert 32 0x1.1f11d8daab5b6p-1
done
