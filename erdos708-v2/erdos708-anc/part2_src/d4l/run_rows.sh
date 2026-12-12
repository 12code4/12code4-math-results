#!/bin/bash
# d4l task 2: rerun the existing certified checkers (unchanged, imported read-only or run from their own directory,
# bytecode writing off) for every row of the band at c = 13/20, 3/5, 11/20.  Sequential, one core, nice 19.
# Outputs: results/hall_dec3/d4l/rows/.  D4L itself: run_d4l.sh.  The LOC scan above n = 4000: run_loc.sh.
export PYTHONDONTWRITEBYTECODE=1
S=/path/to/erdos-708/src/hall_dec3
R=/path/to/erdos-708/results/hall_dec3/d4l/rows
mkdir -p $R
PY="nice -n 19 python3 -B"
CS="13/20 3/5 11/20"
cd $S/below23 && $PY poly.py $CS > $R/poly.txt 2>&1                                   # S1 Ch HSL HS4L K4 K5 split
cd $S/xv6low && $PY old6.py $CS > $R/old6_X6_XV6.txt 2>&1                             # X6 (XV6)
for c in $CS; do $PY new6a.py sweep $c 20 2200; done > $R/xv7_sweep.txt 2>&1          # XV7
cd $S/below23
for row in D1L D2cL; do for c in $CS; do ROW=$row $PY rowA.py sweep $c 30 25000; done; done > $R/D1L_D2cL.txt 2>&1
for c in $CS; do ROW=D2nL $PY rowA.py sweep $c 60 3000; done > $R/D2nL.txt 2>&1
cd $S/d2n5j && for c in $CS; do $PY d2n5j_A.py tail $c 3000; done > $R/d2n5j_tail.txt 2>&1
cd $S/vvstar
for spec in 13/20:309861:065 3/5:501650:060 11/20:826450:055; do
  c=${spec%%:*}; rest=${spec#*:}; H=${rest%%:*}; tag=${rest#*:}
  f=$R/D3Lv_$tag.txt
  $PY d3l_vv.py sweep $c 100 $H > $f 2>&1
  lf=$(grep -o 'last failing n = [0-9]*' $f | grep -o '[0-9]*$')
  pt=$(grep 'grid points used' $f | sed 's/.*n-count  //' | tr ',' '\n' | paste - - | sort -t: -k2 -n | tail -1 | grep -o '[0-9/]*' | head -2 | tr '\n' ' ')
  $PY d3l_vv.py fail $c $lf >> $f 2>&1
  $PY d3l_vv.py Bfail $c $lf >> $f 2>&1
  $PY d3l_vv.py Bsample $c $((lf + 1)) $H 300 7 $pt >> $f 2>&1
done
cd $S/cntlow && for c in $CS; do $PY cnt.py $c 20 4000; done > $R/cnt_loc.txt 2>&1
$PY -c "
import sys; sys.dont_write_bytecode=True; sys.path.insert(0,'.')
from fractions import Fraction as F
import tail
for c in ('13/20','3/5','11/20'):
    print(c, 'LOC tail (N_t, r, K, B1, B2, Dt, parts):', tail.loc_tail(F(c)), flush=True)
" > $R/cnt_loctail.txt 2>&1
echo DONE > $R/DONE
