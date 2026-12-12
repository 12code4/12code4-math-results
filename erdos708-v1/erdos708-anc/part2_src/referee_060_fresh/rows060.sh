#!/bin/bash
# Fresh referee: rows of the c = 0.6 band above n = 446 (where D3Y is not swept and S36's D3Lv takes over), with the
# REF-3 referee's own exact-interval row checker (results/hall_dec3/referee_bands/band070/rows: dql.c proposes a grid
# point, cert.py certifies it in exact rational intervals), run at c = 3/5.  Not the builder's code.
# usage: rows060.sh WORKDIR OUTDIR   (WORKDIR = a copy of band070/rows with dql built; one core, nice 19)
W=$1; O=$2; cd $W || exit 1
T="timeout 1750 nice -n 19 python3 run_rows.py"
$T fail D3Lv 3 5 446 > $O/rows_fail446.txt 2>&1
for x in "D3Lv 447" "D2nL 227" "D2cL 112" "D1L 81"; do set -- $x; $T pass $1 3 5 $2 1000 1; done > $O/rows_pass_to1000.txt 2>&1
for r in D3Lv D2nL D2cL D1L; do $T pass $r 3 5 1003 5000 7; done > $O/rows_pass_1003_5000.txt 2>&1
timeout 1750 nice -n 19 python3 -c "
import random, math
from run_rows import passes
random.seed(6006)
H=501650
ns=sorted(set(int(math.exp(random.uniform(math.log(5000),math.log(H)))) for _ in range(120))|{H})
r=passes('D3Lv',3,5,ns); bad=[x for x in r if x[1]!='PASS']
print(f'D3Lv c=3/5: {len(ns)} log-uniform n in [5000,{H}] (incl. {H}): not certified {len(bad)} {bad[:5]}',flush=True)
" > $O/rows_D3Lv_logu.txt 2>&1
echo DONE >> $O/rows_D3Lv_logu.txt
