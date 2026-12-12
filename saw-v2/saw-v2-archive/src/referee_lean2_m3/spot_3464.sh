#!/usr/bin/env bash
# Referee round 3 (machine 3, 2026-11-27): brute-force spot check for 3.4.6.4 (h = x + y, s = x - y), complementing
# the round-1 series check (W <= 12, n <= 22, all 6 classes, results/referee_lean2_m3/series/):
#   (a) lean_cert vs eval_cert bit for bit and lean-table series vs brute force at the W = 26 certificate's x (W <= 10);
#   (b) rigorous containment of every --lean2 1 bracket (W <= 10, all classes) in the brute-force interval
#       (n <= 22, tail bound from K_t, t <= 10) at the certificate's x_c and at x = 2^-5.
# 1 thread, nice 19, ulimit -v 600000.  Run from the worktree root.  Usage: spot_3464.sh OUTDIR
set -u
O=$1; S=problems/saw/src; L=$S/lattices/3-4-6-4.lat; XC=$(grep -m1 '^XC' problems/saw/results/arch_m3/3-4-6-4_W26_p2_cert.txt | awk '{print $2}')
mkdir -p $O; ulimit -v 600000; export OMP_NUM_THREADS=1
t0=$(date +%s)
$S/referee_lean2_m3/series_cmp.sh $O 3-4-6-4 "1 1 1 -1" 10 22 $XC "0 1 2 3 4 5"
echo "(a) x=$XC wall=$(( $(date +%s) - t0 ))s"
for x in $XC 0x1p-5; do
  t0=$(date +%s); tag=${x//./_}
  nice -n 19 build/bper $L 1 1 1 -1 --threads 1 --starts 0,1,2,3,4,5 --lean --lean2 1 --cert 11 $x > $O/3464_lean2_$tag.txt
  bf=""
  for i in 0 1 2 3 4 5; do nice -n 19 build/brute $L 1 1 $i 10 22 10 > $O/3464_brute_${tag}_i$i.txt; bf="$bf $O/3464_brute_${tag}_i$i.txt"; done
  python3 $S/referee_lean2_m3/contain.py $O/3464_lean2_$tag.txt $bf > $O/3464_contain_$tag.txt
  echo "(b) x=$x: $(tail -n 1 $O/3464_contain_$tag.txt) wall=$(( $(date +%s) - t0 ))s"
done
