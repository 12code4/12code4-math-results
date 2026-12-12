#!/bin/bash
# band055: certificates for the band starts of [c', 0.6), c' = 0.55 .. 0.59, with the current rows (one core, nice 19;
# one STEP per call, each well under 30 min).  Outputs results/hall_dec3/band055/rows055/.
#   STEP=vvs     VVs tables on the grids 1/100, 1/200, 1/400, 1/800 (vvs_fine.py) and the independent check of the
#                1/200 table (vvs_fine_check.py: tree enumeration + brute force, max <= 90)
#   STEP=d4pA    D4P with pieces of width 1/200: checker A sweeps (0.55: [250, 633]; c' > 0.55: [250, 517]),
#                certified failure (A) at n0 - 1
#   STEP=d4pB_<c-tag>   checker B: certified failure at n0 - 1, pass at n0 (own search)
#   STEP=d4pBr_<c-tag> NA=.. NB=..   checker B at every n of [NA, NB] at checker A's per-piece grid point (B's own
#                search where it cannot certify A's point); [n0, 633] at 0.55, [n0, 517] above
#   STEP=d3y     D3Y (S40) at the five c': checker A sweep [100, 526] (D3Lv at 0.55 covers n >= 526, S36), A and B
#                certified failure at n0 - 1, B at A's grid point on a sample of n in [n0, 526]
#   STEP=x6c     X6C (S40) at 0.55: A sweep [60, 526] (S23 X6 holds from 500), A and B failure at n0 - 1, B sample
#   STEP=xv7     XV7 checker B (new6b.py) at 0.55: every n in [187, 517], certified failure at 186
#   STEP=hs4     HS4G checkers A and B at c' = 0.55 .. 0.59 for n in [16, 640] (S39's scripts, unchanged)
set -e
SRC=/path/to/erdos-708/src/hall_dec3
R=/path/to/erdos-708/results/hall_dec3/band055; O=$R/rows055; mkdir -p $O
PY="nice -n 19 python3 -B"
T200=$R/vvs_q4_d200.txt
cd $SRC/band055
case $STEP in
  vvs)   for D in 100 200 400 800; do $PY vvs_fine.py 4 $D $((3 * D)) $R/vvs_q4_d$D.txt > /dev/null; done
         $PY vvs_fine_check.py $T200 90 > $O/vvs_d200_check.txt ;;
  d4pA)  f=$O/D4P200_A.txt; : > $f
         $PY d4pf.py 200 $T200 A-sweep 11/20 250 633 >> $f
         for c in 14/25 57/100 29/50 59/100; do $PY d4pf.py 200 $T200 A-sweep $c 250 517 >> $f; done
         for c in 11/20 14/25 57/100 29/50 59/100; do
           lf=$(grep "c=$c " $f | grep -o 'last failing n = [0-9]*' | grep -o '[0-9]*$')
           [ -n "$lf" ] && $PY d4pf.py 200 $T200 A-fail $c $lf >> $f
         done ;;
  d4pB_*) c=$(echo ${STEP#d4pB_} | tr _ /); f=$O/D4P200_B_$(echo $c | tr / _).txt
         lf=$(grep "checker A  c=$c  n in" $O/D4P200_A.txt | grep -o 'last failing n = [0-9]*' | grep -o '[0-9]*$')
         ( $PY d4pf.py 200 $T200 B-fail $c $lf; $PY d4pf.py 200 $T200 B-pass $c $((lf + 1)) ) > $f ;;
  d4pBr_*) c=$(echo ${STEP#d4pBr_} | tr _ /); f=$O/D4P200_Br_$(echo $c | tr / _)_${NA}_${NB}.txt
         $PY d4pf.py 200 $T200 B-atA-range $c $NA $NB > $f ;;
  d3y)   cd $SRC/lower060; f=$O/D3Y_sub.txt; : > $f
         for c in 11/20 14/25 57/100 29/50 59/100; do
           $PY d3y.py sweep $c 100 526 > $O/tmp_d3y.txt; cat $O/tmp_d3y.txt >> $f
           lf=$(grep -o 'last failing n = [0-9]*' $O/tmp_d3y.txt | grep -o '[0-9]*$')
           pt=$(grep 'grid points used' $O/tmp_d3y.txt | sed 's/.*n-count  //' | tr ',' '\n' | paste - - | sort -t: -k2 -n | tail -1 | grep -o '[0-9/]*' | head -2 | tr '\n' ' ')
           $PY d3y.py fail $c $lf >> $f; $PY d3y.py Bfail $c $lf >> $f
           $PY d3y.py Bsample $c $((lf + 1)) 526 ${NS:-40} 7 $pt >> $f
         done; rm -f $O/tmp_d3y.txt ;;
  x6c)   cd $SRC/lower060; f=$O/X6C_055.txt
         $PY x6c.py sweep 11/20 60 526 > $f
         lf=$(grep -o 'last failing n = [0-9]*' $f | grep -o '[0-9]*$')
         T=$(grep 'T used' $f | sed 's/.*T used: //' | tr ',' '\n' | sort -t: -k2 -n | tail -1 | cut -d: -f1 | tr -d ' ')
         $PY x6c.py fail 11/20 $lf >> $f; $PY x6c.py Bfail 11/20 $lf >> $f
         $PY x6c.py Bsample 11/20 $((lf + 1)) 526 ${NS:-150} 11 $T >> $f ;;
  xv7)   cd $SRC/xv6low; f=$O/xv7B_055.txt
         ( $PY new6b.py range 11/20 187 517 1; $PY new6b.py fail 11/20 186 ) > $f 2>&1 ;;
  hs4)   cd $SRC/hs4; f=$O/hs4g_sub.txt; : > $f
         for c in 11/20 14/25 57/100 29/50 59/100; do
           $PY hs4cert.py $c 16 640 | tail -2 >> $f; $PY hs4cert_b.py $c 16 640 | tail -1 >> $f
         done ;;
esac
