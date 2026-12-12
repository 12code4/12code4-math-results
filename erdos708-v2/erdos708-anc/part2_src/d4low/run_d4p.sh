#!/bin/bash
# d4low: all certificates for row D4P (sequential, one core, nice 19).  Outputs in results/hall_dec3/d4low/.
# STEP=vvs | A055 | B055 | sub | guards | poly   (run one step per call; each well under 30 min)
set -e
cd /path/to/erdos-708/src/hall_dec3/d4low
OUT=/path/to/erdos-708/results/hall_dec3/d4low
PY="nice -n 19 python3 -B"
case $STEP in
  vvs)    $PY vvs.py 4 60 > $OUT/vvs_q4_gen.txt; $PY vvs_check.py 4 90 > $OUT/vvs_q4_check.txt ;;
  A055)   $PY d4p_A.py sweep 11/20 400 2145 > $OUT/D4P_A_055.txt; $PY d4p_A.py fail 11/20 633 >> $OUT/D4P_A_055.txt ;;
  B055)   ($PY d4p_B.py pass 11/20 634; $PY d4p_B.py fail 11/20 633; $PY d4p_B.py sample 11/20 634 2145 298 7) > $OUT/D4P_B_055.txt ;;
  sub)    # sub-bands: n >= 768 is closed for every M >= 0.55 n^2 (band start at 0.55), so sweep [400, 767] only
          for c in ${CS:-14/25 57/100 29/50 59/100}; do
            f=$OUT/D4P_sub_$(echo $c | tr / _).txt
            $PY d4p_A.py sweep $c 400 767 > $f
            lf=$(grep -o 'last failing n = [0-9]*' $f | grep -o '[0-9]*$')
            $PY d4p_A.py fail $c $lf >> $f
            $PY d4p_B.py pass $c $((lf + 1)) >> $f; $PY d4p_B.py fail $c $lf >> $f
            $PY d4p_B.py sample $c $((lf + 1)) 767 60 7 >> $f
          done ;;
  guards) $PY g_d4p.py 16,20,24,28,32,40,48,56,64 4 1/2 3/5 12 20261204 > $OUT/g_d4p_small.txt
          $PY g_d4p.py 80,96,112,128 3 1/2 3/5 6 20261205 > $OUT/g_d4p_big.txt ;;
  poly)   cd ../below23 && $PY poly.py 11/20 14/25 57/100 29/50 59/100 > $OUT/poly_sub.txt ;;
esac
