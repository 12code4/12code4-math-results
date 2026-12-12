#!/bin/bash
# band050: certify the D4P-VVu sub-band starts with checkers A and B, ONE process at a time, nice 19, each job capped
# at 30 min (timeout 1750; rc 124 = cut, re-split).  Per sub-band (c', start):
#   A-fail and B-fail at start-1 (certified failure), B-atA-range over [start, 596] in slices of <= 25 n
#   (B at A's per-piece grid points, own search where needed; it also re-runs A at every n, so "not certified none"
#   means A and B both pass at every n of the slice).
# Route IV: half/dqpuf.py (k <= n+3).  Route III: half/d4puf.py (S38, k <= n+1).  Starts from rows050/scan*_A.txt.
# Log: results/hall_dec3/band050/rows050/subcert050.log (one line per job).  Done jobs (same line key) are skipped.
SRC=/path/to/erdos-708/src/hall_dec3
R=/path/to/erdos-708/results/hall_dec3
RHO=$R/half/eve/vvs_q4_d200_s75.txt; UT=$R/half/vvu/vvu_q4_d200_s75.txt
LOG=$R/band050/rows050/subcert050.log; touch $LOG
NTOP=596; SL=25
run() {  # key cmd...
  local key="$1"; shift
  grep -q "^$key rc 0 " $LOG && return 0
  local s=$(date +%s); out=$(timeout 1750 nice -n 19 python3 -B "$@" 2>&1); rc=$?
  echo "$key rc $rc $(( $(date +%s) - s )) s $(date -u +%FT%TZ) :: $(echo "$out" | tail -1)" >> $LOG
}
JOBS=${JOBS:-"IV:51/100:583 IV:13/25:569 IV:53/100:543 IV:27/50:505 III:8/15:494 III:27/50:487"}
for j in $JOBS; do
  rt=${j%%:*}; rest=${j#*:}; c=${rest%:*}; st=${rest#*:}
  if [ $rt = IV ]; then P=$SRC/half/dqpuf.py; else P=$SRC/half/d4puf.py; fi
  run "$rt c=$c A-fail $((st-1))" $P 200 $RHO $UT A-fail $c $((st-1))
  run "$rt c=$c B-fail $((st-1))" $P 200 $RHO $UT B-fail $c $((st-1))
  lo=$st
  while [ $lo -le $NTOP ]; do hi=$(( lo+SL-1 )); [ $hi -gt $NTOP ] && hi=$NTOP
    run "$rt c=$c B-atA-range $lo $hi" $P 200 $RHO $UT B-atA-range $c $lo $hi
    lo=$(( hi+1 ))
  done
done
