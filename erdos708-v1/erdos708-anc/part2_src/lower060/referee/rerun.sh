#!/bin/bash
# Referee 2 (lower060 §3-§4): rerun the agent's checkers d3y.py / x6c.py (unchanged) near the stated thresholds.
# Two lanes (one per row), nice 19.  Output: results/hall_dec3/lower060/referee/rerun_{d3y,x6c}.txt
cd /path/to/erdos-708/src/hall_dec3/lower060
OUT=/path/to/erdos-708/results/hall_dec3/lower060/referee
PY="nice -n 19 python3 -B"
(
for spec in "3/5 289 103/50" "13/20 239 101/50"; do
  set -- $spec; c=$1; n=$2; T=$3; n1=$((n+1))
  $PY d3y.py sweep $c $((n-10)) $((n+12))
  $PY d3y.py fail $c $n
  $PY d3y.py Bfail $c $n
  for m in $n1 $((n+2)) $((n+5)) $((n+11)) 446; do $PY d3y.py Bpass $c $m $T 1; done
done
) > $OUT/rerun_d3y.txt 2>&1 &
(
for spec in "3/5 103 267/100" "13/20 88 67/25"; do
  set -- $spec; c=$1; n=$2; T=$3; n1=$((n+1))
  $PY x6c.py sweep $c $((n-10)) $((n+12))
  $PY x6c.py fail $c $n
  $PY x6c.py Bfail $c $n
  for m in $n1 $((n+2)) $((n+5)) $((n+11)) 446; do $PY x6c.py Bpass $c $m $T; done
done
) > $OUT/rerun_x6c.txt 2>&1 &
wait
echo DONE
