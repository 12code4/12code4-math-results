#!/usr/bin/env bash
# Referee (machine 3, 2026-11-27): small-W generator check of the lean tables.  Per lattice and start class:
#   brute  (my DFS from the definitions, brute.c)            -> BR lines
#   lean_harness (lean tables of the code under review)       -> LSER, STRUCT, RES, LCERT lines
#   bridges_per --series (tm_build route)                     -> SER lines
# then compare_series.py.  1 thread, nice 19, ulimit -v 600000.  Run from the worktree root.
# Usage: series_cmp.sh OUTDIR LAT "HA HB SC SD" WMAX NMAX XHEX "CLASSES"
set -u
O=$1; LAT=$2; HS=$3; WM=$4; NM=$5; X=$6; CL=$7
L=problems/saw/src/lattices/$LAT.lat
mkdir -p $O
set -- $HS
ulimit -v 600000
for i in $CL; do
  nice -n 19 build/brute $L $1 $2 $i $WM $NM 0 > $O/${LAT}_brute_i$i.txt
  nice -n 19 build/lean_harness $L $1 $2 $3 $4 $i $WM $NM $X > $O/${LAT}_harness_i$i.txt
  OMP_NUM_THREADS=1 nice -n 19 build/bper $L $1 $2 $3 $4 --threads 1 --starts $i --series $WM $NM > $O/${LAT}_series_i$i.txt
done
python3 problems/saw/src/referee_lean2_m3/compare_series.py $O $LAT "$CL" | tee $O/${LAT}_compare.txt
