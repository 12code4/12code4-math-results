#!/bin/bash
# Cloud share of the strip run on work050L.
#   A: n = 201..399 now, 1 process (3 of the 4 cores are busy with run055 until it ends).
#   B: n = 400..495 once run055's wall.txt shows "ALL 290..517 done", 3 processes.
# n <= 200 of work050L was already run through cert2 on work050 (Entry 282 item 3).
# Both halves use drive050Lg.sh (cert2g, resumable per block, distinct block tags, same run dir); check with verify050Lg.sh.
# Resume after a container reclaim: rerun this script (finished blocks are skipped).
D=$(cd $(dirname $0) && pwd)
P=/path/to/runs/pilot050; R=$P/run050L; mkdir -p $R
W055=/path/to/runs/cert2/run055/wall.txt
PROCS=1 $D/drive050Lg.sh 201 399 5 >> $P/chain050L_A.log 2>&1 &
until grep -q '^ALL 290\.\.517 done' $W055 2>/dev/null; do sleep 600; done
if [ -f $R/PC_TAKES_400_495 ]; then echo "B skipped (PC marker) $(date -u +%FT%TZ)" >> $P/chain050L_B.log; wait; exit 0; fi
PROCS=3 $D/drive050Lg.sh 400 495 5 >> $P/chain050L_B.log 2>&1
wait
echo "chain done $(date -u +%FT%TZ)" >> $P/chain050L_B.log
