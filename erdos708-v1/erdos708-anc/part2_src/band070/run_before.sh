#!/bin/bash
# Reruns of the existing checkers (unchanged, from their own directories) at c = 7/10 and 2/3.  Output: results/hall_dec3/band070/before/
export PYTHONDONTWRITEBYTECODE=1
R=/path/to/erdos-708/results/hall_dec3/band070/before
S=/path/to/erdos-708/src/hall_dec3
q1() {
 cd $S/thm14; for c in 7/10 2/3; do nice -n 19 python3 h17.py D3 $c; done > $R/h17_D3.txt 2>&1
 cd $S/xv6low; nice -n 19 python3 old6.py 7/10 2/3 > $R/old6_X6_XV6.txt 2>&1
 for c in 7/10 2/3; do nice -n 19 python3 new6a.py sweep $c 20 760; done > $R/xv7_A_sweep.txt 2>&1
 nice -n 19 python3 new6a.py fail 7/10 108 > $R/xv7_A_fail.txt 2>&1; nice -n 19 python3 new6a.py fail 2/3 122 >> $R/xv7_A_fail.txt 2>&1
}
q2() {
 cd $S/d2n5j; for c in 7/10 2/3; do nice -n 19 python3 d2n5j_A.py sweep $c 50 3000; nice -n 19 python3 d2n5j_A.py tail $c 3000; done > $R/d2n5j_A_sweep.txt 2>&1
 cd $S/cntlow; for c in 7/10 2/3; do nice -n 19 python3 tail.py $c; done > $R/cnt_tail.txt 2>&1
 cd $S/d2n5j; nice -n 19 python3 lowD.py 700 7/10 2/3 > $R/lowD.txt 2>&1
}
q1 & q2 & wait
echo done > $R/DONE
