#!/bin/bash
# d4l: certificates for row D4L (sequential, one core, nice 19).  Outputs in results/hall_dec3/d4l/.
# Per c: checker A sweep of every n in [lo, H] (H = S22's certified D4 threshold at c = 11/20, above which S22's D4
# (h17.py, independent of Lemma VV*) takes over; at c = 3/5, 13/20 Lemma K4 closes m' = 4 from n = 223 / 94, so the
# sweep only reports where D4L itself starts), checker A and B certified failure at every grid point at the last
# failing n, checker B pass on n0 and ~300 log-uniform random n in [n0, H] (seed 7).
set -e
cd /path/to/erdos-708/src/hall_dec3/d4l
OUT=/path/to/erdos-708/results/hall_dec3/d4l
PY="nice -n 19 python3 -B"
for spec in ${SPECS:-11/20:1500:33043156:055 3/5:1500:400000:060 13/20:3000:400000:065}; do
  c=${spec%%:*}; rest=${spec#*:}; lo=${rest%%:*}; rest=${rest#*:}; H=${rest%%:*}; tag=${rest#*:}
  f=$OUT/D4L_$tag.txt
  $PY d4l.py D4L sweep $c $lo $H > $f
  lf=$(grep -o 'last failing n = [0-9]*' $f | grep -o '[0-9]*$')
  pt=$(grep 'grid points used' $f | sed 's/.*n-count  //' | tr ',' '\n' | paste - - | sort -t: -k2 -n | tail -1 | grep -o '[0-9/]*' | head -2 | tr '\n' ' ')
  $PY d4l.py D4L fail $c $lf >> $f
  $PY d4l.py D4L Bfail $c $lf >> $f
  $PY d4l.py D4L Bpass $c $((lf + 1)) $pt >> $f
  $PY d4l.py D4L Bsample $c $((lf + 1)) $H 300 7 $pt >> $f
done
echo DONE > $OUT/DONE_run_d4l
