#!/usr/bin/env bash
# Referee 4.6.12 W = 35 (machine 3, 2026-11-28): recompute the W >= 32 rows and three top spans of round 2.
# (1) exact path (tm_build + eval_cert, no --lean/--lean2) wherever a span fits in <= ~3 GB:
#     classes 2, 5, 9, 10: W = 32, 34; classes 6, 7: W = 32, 33; classes 8, 11: W = 33;
# (2) the lab's lean path, fresh build (no --leanload): class 3 W = 32, 33 (lean2) + top W = 35; class 6 W = 34 (lean2)
#     + top; class 8 W = 34 (lean2) + top.  One process at a time, 1 thread, nice 19, ulimit -v 5 GB (run1.sh).
# Usage (from the worktree root): run_top_rows.sh
set -u
O=problems/saw/results/referee_4612_W35_m3/rows
L=problems/saw/src/lattices/4-6-12.lat
X=0x1.1f11d8daab5b6p-1
R=problems/saw/src/arch_m3/run1.sh
gate() { a=$(free -g | awk '/^Mem:/{print $7}'); if [ "$a" -lt 7 ]; then echo "$(date -u +%T) only $a GB available, stop before $1" >> $O/top_rows_skipped.txt; exit 1; fi; }
export OMP_NUM_THREADS=1
for i in 2 5 9 10; do gate "exact $i"; $R 5000000 $O/exact_W32-34_p2_start$i.txt build/bper6 $L 1 1 1 -1 --threads 1 --starts $i --topskip $i --certfrom 32 --cert 35 $X; done
for i in 6 7; do gate "exact $i"; $R 5000000 $O/exact_W32-33_p2_start$i.txt build/bper6 $L 1 1 1 -1 --threads 1 --starts $i --topskip $i --certfrom 32 --cert 34 $X; done
for i in 8 11; do gate "exact $i"; $R 5000000 $O/exact_W33_p2_start$i.txt build/bper6 $L 1 1 1 -1 --threads 1 --starts $i --topskip $i --certfrom 33 --cert 34 $X; done
gate "lean 3"; $R 5000000 $O/lean_W32-35_p2_start3.txt build/bper6 $L 1 1 1 -1 --threads 1 --starts 3 --lean --lean2 22 --certfrom 32 --cert 35 $X
gate "lean 6"; $R 5000000 $O/lean_W34-35_p2_start6.txt build/bper6 $L 1 1 1 -1 --threads 1 --starts 6 --lean --lean2 22 --certfrom 34 --cert 35 $X
gate "lean 8"; $R 5000000 $O/lean_W34-35_p2_start8.txt build/bper6 $L 1 1 1 -1 --threads 1 --starts 8 --lean --lean2 22 --certfrom 34 --cert 35 $X
echo "$(date -u +%T) all done" >> $O/top_rows_done.txt
