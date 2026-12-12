#!/usr/bin/env bash
# Referee round 2 (machine 3, 2026-11-27): spot recomputation for 3^3.4^2 (new lattice in this lane; h = y, s = x).
#   (a) series: brute.c vs lean_harness (lean tables) vs bridges_per --series, W <= 10, n <= 18, both classes,
#       plus lean_cert vs eval_cert bit for bit at the certificate's x (series_cmp.sh);
#   (b) containment of every --lean2 1 bracket (all spans two-sided lean, W <= 10) in the rigorous brute-force
#       interval, at the certificate's x_c and at x = 2^-7 (contain.py).
# 1 thread, nice 19, ulimit -v 600000.  Run from the worktree root.  Usage: spot_33344.sh OUTDIR
set -u
O=$1; S=problems/saw/src; L=$S/lattices/3-3-3-4-4.lat; XC=0x1.3365905a7f62ap-2
mkdir -p $O; ulimit -v 600000; export OMP_NUM_THREADS=1
t0=$(date +%s)
$S/referee_lean2_m3/series_cmp.sh $O 3-3-3-4-4 "0 1 1 0" 10 18 $XC "0 1"
echo "(a) wall=$(( $(date +%s) - t0 ))s"
for x in $XC 0x1p-7; do
  t0=$(date +%s); tag=${x//./_}
  nice -n 19 build/bper $L 0 1 1 0 --threads 1 --starts 0,1 --lean --lean2 1 --cert 11 $x > $O/33344_lean2_$tag.txt
  for i in 0 1; do nice -n 19 build/brute $L 0 1 $i 10 18 10 > $O/33344_brute_${tag}_i$i.txt; done
  python3 $S/referee_lean2_m3/contain.py $O/33344_lean2_$tag.txt $O/33344_brute_${tag}_i0.txt $O/33344_brute_${tag}_i1.txt > $O/33344_contain_$tag.txt
  echo "(b) x=$x: $(tail -n 1 $O/33344_contain_$tag.txt) wall=$(( $(date +%s) - t0 ))s"
done
