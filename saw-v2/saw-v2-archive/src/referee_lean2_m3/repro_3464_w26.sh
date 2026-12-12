#!/usr/bin/env bash
# Referee round 3 (machine 3, 2026-11-27): rerun from scratch (fresh lean_build, no --leanload) the 3.4.6.4 W = 26
# round-2 start classes that fit in 600 MB, with my own build of today's source, and compare XC/CERT/LOW lines with the
# committed start files.  Also: a loaded file with weight index 3 (valid checksum) must be refused.
# Usage (from the worktree root): repro_3464_w26.sh BPER OUTDIR "CLASSES"
set -u
B=$1; O=$2; CL=$3; R=problems/saw/results/arch_m3; L=problems/saw/src/lattices/3-4-6-4.lat
mkdir -p $O; ulimit -v 600000; export OMP_NUM_THREADS=1
f() { grep -E "^(XC|CERT|LOW) " "$1" | sort; }
X=$(grep -m1 '^XC' $R/3-4-6-4_W26_p2_start0.txt | awk '{print $2}')
for i in $CL; do
  t0=$(date +%s)
  nice -n 19 $B $L 1 1 1 -1 --threads 1 --starts $i --lean --lean2 19 --cert 26 $X > $O/3-4-6-4_W26_p2_start${i}_repro.txt 2>&1; rc=$?
  cmp -s <(f $R/3-4-6-4_W26_p2_start$i.txt) <(f $O/3-4-6-4_W26_p2_start${i}_repro.txt) && r=IDENT || r=DIFF
  echo "start $i rc=$rc $r ($(f $O/3-4-6-4_W26_p2_start${i}_repro.txt | wc -l) lines) wall=$(( $(date +%s) - t0 ))s"
done
