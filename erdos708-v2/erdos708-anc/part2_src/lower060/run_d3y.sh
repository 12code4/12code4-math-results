#!/bin/bash
# lower060: certificates for row D3Y at c = 3/5, 31/50, 13/20 (one core, nice 19).  Outputs results/hall_dec3/lower060/D3Y_<tag>.txt
# checker A sweep of every n in [100, 446] (above 446 D3Lv at c = 3/5 (S33, n0 447) covers every M >= 0.6 n^2);
# checker A and B certified failure at the last failing n; checker B pass at every n in [n0, 446] (all n, not a sample).
set -e
cd /path/to/erdos-708/src/hall_dec3/lower060
OUT=/path/to/erdos-708/results/hall_dec3/lower060
PY="nice -n 19 python3 -B"
for spec in 3/5:060 31/50:062 13/20:065; do
  c=${spec%%:*}; tag=${spec#*:}; f=$OUT/D3Y_$tag.txt
  $PY d3y.py sweep $c 100 446 > $f
  lf=$(grep -o 'last failing n = [0-9]*' $f | grep -o '[0-9]*$')
  pt=$(grep 'grid points used' $f | sed 's/.*n-count  //' | tr ',' '\n' | paste - - | sort -t: -k2 -n | tail -1 | grep -o '[0-9/]*' | head -2 | tr '\n' ' ')
  $PY d3y.py fail $c $lf >> $f
  $PY d3y.py Bfail $c $lf >> $f
  $PY d3y.py Bsample $c $((lf + 1)) 446 2000 7 $pt >> $f
done
echo DONE > $OUT/DONE_run_d3y
