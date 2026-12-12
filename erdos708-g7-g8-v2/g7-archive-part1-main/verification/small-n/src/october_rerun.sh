#!/bin/bash
# lane runner: each lane runs its commands sequentially, logs time
cd /home/user/math-lab/problems/erdos-708
OUT=results/rerun-n6-2026-11-28   # now archived as verify-g7/small-n/results/october-rerun-2026-11-28
run() { lane=$1; shift; echo "\$ $*" >> $OUT/$lane.txt; t0=$(date +%s); "$@" >> $OUT/$lane.txt 2>&1; rc=$?; echo "[exit $rc, $(( $(date +%s)-t0 )) s]" >> $OUT/$lane.txt; echo >> $OUT/$lane.txt; }
lane1() { run n4 python3 src/n4_certify.py --small --casea --m11; run n4 python3 src/referee_check.py --table;
  run n5upper python3 src/n5_upper_check.py --quick --t7 --t6;
  for a in "--wtest" "--ftable" "--free --ftable" "--free --surv 7 62" "--free --cert 20 62" "--free --ge 7 62" "--free --peeltest" "--tcap 3000 --g344 86 299" "--g344r 86 5000 300"; do run n6 python3 src/n6_peel.py $a; done; }
lane2() { run n5branches python3 src/n5_branches_check.py --t3p --m21 --pl3 --gain --c2plus --r3p --abstract --abstract2 --sanity --r5sc 200; }
lane3() { run r5prime python3 src/r5prime_gt.py 40 120; run r5prime python3 src/r5prime_gt.py 121 200;
  run r5prime python3 src/r5prime_absgt2.py U0 U1:p U2:p2; run r5prime python3 src/r5prime_absgt3.py U1:p U2:p2 U2:pq; run r5prime python3 src/r5prime_absgt4.py U2:pq U3:p3;
  run r5prime python3 -c "import sys; sys.path.insert(0,'src'); import r5prime_absgt4; r5prime_absgt4.PLB=(7,7,7); r5prime_absgt4.run('U3:p2q')";
  run r5prime python3 src/r5prime_pqr.py; run r5prime python3 src/r5prime_pqr2.py; }
lane1 & lane2 & lane3 & wait
echo ALLDONE > $OUT/DONE
