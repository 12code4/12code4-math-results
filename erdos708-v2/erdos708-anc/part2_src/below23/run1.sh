#!/bin/bash
# below23 batch 1: existing checkers, unchanged, at c in {13/20, 3/5, 11/20, 1/2, 49/100, 2021/4200 (= 10/21 + 1/200)}.
# Two queues (2 cores), nice 19.  Output: results/hall_dec3/below23/run1/
export PYTHONDONTWRITEBYTECODE=1
S=/path/to/erdos-708/src/hall_dec3
R=/path/to/erdos-708/results/hall_dec3/below23/run1
mkdir -p $R
CS="13/20 3/5 11/20 1/2 49/100 2021/4200"
q1() {
  cd $S/xv6low
  nice -n 19 python3 old6.py $CS > $R/old6_X6_XV6.txt 2>&1
  for c in $CS; do nice -n 19 python3 new6a.py sweep $c 20 2200; done > $R/xv7_sweep.txt 2>&1
  cd $S/thm14
  for c in 13/20 3/5 11/20 1/2 49/100 2021/4200; do nice -n 19 python3 h17.py D3 $c; done > $R/h17_D3.txt 2>&1
  for c in 11/20 1/2 49/100 2021/4200; do nice -n 19 python3 h17.py D4 $c; nice -n 19 python3 h17.py D4k3 $c; done > $R/h17_D4.txt 2>&1
  echo done > $R/DONE_q1
}
q2() {
  cd $S/below23
  for row in D1L D2cL; do for c in $CS; do ROW=$row RELAX=1 nice -n 19 python3 rowA.py sweep $c 30 25000; done; done > $R/D1L_D2cL.txt 2>&1
  for c in 13/20 3/5 11/20; do ROW=D2nL nice -n 19 python3 rowA.py sweep $c 60 3000; done > $R/D2nL.txt 2>&1
  cd $S/d2n5j
  for c in 13/20 3/5 11/20; do nice -n 19 python3 d2n5j_A.py tail $c 3000; done > $R/d2n5j_tail.txt 2>&1
  cd $S/cntlow
  for c in 13/20 3/5 11/20; do nice -n 19 python3 cnt.py $c 20 4000; done > $R/cnt_loc.txt 2>&1
  nice -n 19 python3 -c "
import sys; sys.dont_write_bytecode=True; sys.path.insert(0,'.')
from fractions import Fraction as F
import tail
for c in ('13/20','3/5','11/20'):
    print(c, 'LOC tail (N_t, r, K, B1, B2, Dt, parts):', tail.loc_tail(F(c)), flush=True)
" > $R/cnt_loctail.txt 2>&1
  cd $S/below23
  ROW=D3L nice -n 19 python3 rowA.py sweep 13/20 400 400000 > $R/D3L_065.txt 2>&1
  echo done > $R/DONE_q2
}
q1 & q2 & wait
