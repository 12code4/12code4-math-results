#!/bin/bash
# sequential certified runs, 2 threads; results appended to results.txt, logs in logs/
cd /home/user/audit-colouring/sqfree
mkdir -p logs
export OMP_NUM_THREADS=2
run() { local q=$1 k=$2; local t0=$SECONDS
  ./lam $q $k 150 8e-15 0 > logs/q${q}k${k}.out 2> logs/q${q}k${k}.err
  echo "$(cat logs/q${q}k${k}.out) secs=$((SECONDS-t0))" >> results.txt; }
for k in $(seq 3 22); do run 3 $k; done
for k in $(seq 3 10); do run 6 $k; done
for k in $(seq 3 12); do run 5 $k; done
for k in $(seq 3 16); do run 4 $k; done
echo DONE >> results.txt
