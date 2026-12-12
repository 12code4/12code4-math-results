#!/bin/bash
# lower060: certificates for row X6C at c = 3/5, 31/50, 13/20 (one core, nice 19).  Outputs results/hall_dec3/lower060/X6C_<tag>.txt
# checker A sweep of every n in [60, 446] at M0 = c n^2 (above 446 the S23 X6 row already holds at c = 3/5: thr060.tsv);
# checker A and B certified failure at the last failing n (every T in 1.10..4.50); checker B pass at ~150 log-uniform n.
set -e
cd /path/to/erdos-708/src/hall_dec3/lower060
OUT=/path/to/erdos-708/results/hall_dec3/lower060
PY="nice -n 19 python3 -B"
for spec in 3/5:060 31/50:062 13/20:065; do
  c=${spec%%:*}; tag=${spec#*:}; f=$OUT/X6C_$tag.txt
  $PY x6c.py sweep $c 60 446 > $f
  lf=$(grep -o 'last failing n = [0-9]*' $f | grep -o '[0-9]*$')
  T=$(grep 'T used' $f | sed 's/.*T used: //' | tr ',' '\n' | sort -t: -k2 -n | tail -1 | cut -d: -f1 | tr -d ' ')
  $PY x6c.py fail $c $lf >> $f
  $PY x6c.py Bfail $c $lf >> $f
  $PY x6c.py Bsample $c $((lf + 1)) 446 150 11 $T >> $f
done
echo DONE > $OUT/DONE_run_x6c
