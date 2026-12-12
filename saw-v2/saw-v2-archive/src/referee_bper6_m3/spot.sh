#!/usr/bin/env bash
# Referee of the bper6 phase-2 certificates (2026-11-27): small-W spot checks of the bper6 code paths against my
# independent brute force (brute.c).  For one lattice, all start classes:
#   (a) series: BR (brute.c) = SER (bper --series, tm_build) = LSER (lean tables, via the lab's lean_harness.c
#       compiled against today's bridges_per.c); RES lines: lean_cert vs eval_cert bit for bit at XHEX;
#   (b) containment: every bracket of `bper --lean --lean2 1 --cert WB X` (two-sided lean2 rows W < WB, lean top
#       row W = WB lower-only) against the rigorous brute-force interval [S_N, S_N + T], at X = 2^-3 and X = 2^-5 (the tail bound needs (DEG-1) X < 1).
# Every process: ulimit -v 2500000, nice -n 19, 1 thread.
# Usage: spot.sh BUILDDIR OUTDIR LATNAME "HA HB SC SD" WB NB XHEX DEG "CLASSES"
set -u
B=$1; O=$2; LN=$3; HS=$4; WB=$5; NB=$6; XC=$7; DEG=$8; CL=$9
S=problems/saw/src; L=$S/lattices/$LN.lat; R=$S/referee_bper6_m3
mkdir -p $O; ulimit -v 2500000; export OMP_NUM_THREADS=1
read HA HB SC SD <<< "$HS"
ST=$(echo $CL | tr ' ' ',')
bf=""
for i in $CL; do
  nice -n 19 $B/brute $L $HA $HB $i $WB $NB > $O/${LN}_brute_i$i.txt; bf="$bf $O/${LN}_brute_i$i.txt"
  nice -n 19 $B/lean_harness $L $HA $HB $SC $SD $i $WB $NB $XC > $O/${LN}_lharness_i$i.txt
done
nice -n 19 $B/bper $L $HS --threads 1 --starts $ST --series $WB $NB > $O/${LN}_series.txt
{
  echo "## (a) series, W <= $WB, n <= $NB, classes $CL"
  python3 $R/cmp_series.py series $bf -- $O/${LN}_series.txt $O/${LN}_lharness_i*.txt
  echo "STRUCT lines with stage_mismatch != 0 or closed != 1 or dropped != 0: $(grep -h '^STRUCT' $O/${LN}_lharness_i*.txt | grep -v 'closed=1 dropped=0 .*stage_mismatch=0' | wc -l) of $(grep -h '^STRUCT' $O/${LN}_lharness_i*.txt | wc -l)"
  echo "RES lines (lean_cert vs eval_cert at $XC): $(grep -h '^RES' $O/${LN}_lharness_i*.txt | grep -c 'bit_identical=1') of $(grep -h '^RES' $O/${LN}_lharness_i*.txt | wc -l) bit-identical"
  for x in 0x1p-3 0x1p-5; do
    tag=${x//./_}
    nice -n 19 $B/bper $L $HS --threads 1 --starts $ST --lean --lean2 1 --cert $WB $x > $O/${LN}_lean2_$tag.txt
    echo "## (b) containment at x = $x (--lean --lean2 1 --cert $WB, rc=$?)"
    python3 $R/cmp_series.py contain $x $DEG $O/${LN}_lean2_$tag.txt $bf
  done
} > $O/${LN}_spot_summary.txt 2>&1
cat $O/${LN}_spot_summary.txt
