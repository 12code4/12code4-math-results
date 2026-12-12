#!/bin/bash
# vvstar: all runs for the note (sequential, one core, nice 19).  Outputs in results/hall_dec3/vvstar/.
# 1. Lemma VV* certificate: generate + independent check.  2. Exact brute force (q=3 to 500, q=4 to 200).
# 3. D3L with c_3 = 20/31 (row D3Lv): checker A sweep on [100, H(c)] (H = S22 D3 threshold, above which S22's D3
#    takes over), checker A and B certified failure at the last failing n, checker B pass on n0 + a log-uniform sample.
set -e
cd /path/to/erdos-708/src/hall_dec3/vvstar
OUT=/path/to/erdos-708/results/hall_dec3/vvstar
PY="nice -n 19 python3 -B"
if [ "$1" != "d3l" ]; then
  $PY vvstar_cert.py > $OUT/vvstar_cert.txt
  $PY vvstar_check.py > $OUT/vvstar_check.txt
  $PY vv_brute.py 3 500 > $OUT/vv_brute_q3_N500.txt
  $PY vv_brute.py 4 200 > $OUT/vv_brute_q4_N200.txt
fi
for spec in 7/10:188716:070 2/3:258744:23 13/20:309861:065 3/5:501650:060; do
  c=${spec%%:*}; rest=${spec#*:}; H=${rest%%:*}; tag=${rest#*:}
  f=$OUT/D3Lv_$tag.txt
  $PY d3l_vv.py sweep $c 100 $H > $f
  lf=$(grep -o 'last failing n = [0-9]*' $f | grep -o '[0-9]*$')
  pt=$(grep 'grid points used' $f | sed 's/.*n-count  //' | tr ',' '\n' | paste - - | sort -t: -k2 -n | tail -1 | grep -o '[0-9/]*' | head -2 | tr '\n' ' ')
  $PY d3l_vv.py fail $c $lf >> $f
  $PY d3l_vv.py Bfail $c $lf >> $f
  $PY d3l_vv.py Bsample $c $((lf + 1)) $H 300 7 $pt >> $f
done
echo DONE > $OUT/DONE_run_vv
