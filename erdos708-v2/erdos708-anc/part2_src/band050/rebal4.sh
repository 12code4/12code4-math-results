#!/bin/bash
# Rebalance this container's share for the 4-container split (JOURNAL Entry 287).
# 1. run055: stop at the n415_419 block boundary, then do only n = 420..434 (container takes 435..517).
# 2. strip (work050L): once that is done, restart at 4 processes on n = 201..340, then 421..435
#    (helpers take 341..420 and 436..495).  Interrupted blocks have no .done and are rerun from scratch.
G=/path/to/runs; R55=$G/cert2/run055; RL=$G/pilot050/run050L
S=/path/to/erdos-708/src/hall_dec3
log(){ echo "REBAL4 $* $(date -u +%FT%TZ)" >> $1/wall.txt; }
until [ -f $R55/n415_419.done ]; do sleep 15; done
PG=$(ps -o pgid= -p $(pgrep -f "^/bin/bash ./drive055c2.sh 290 517") | tr -d " "); kill -- -$PG; sleep 5
pkill -f 'work055.tsv 4 . 420 424'; sleep 2; find $R55 -maxdepth 1 -name 'n420_424*' -delete
log $R55 "stopped old driver at n415_419 boundary; this container now does 420..434"
(cd $S/band055 && PROCS=3 ./drive055c2.sh 420 434 5 >> $R55/driver.log 2>&1)
pkill -f '^/bin/bash /path/to/erdos-708/src/hall_dec3/band050/drive050Lg.sh 201 399'; sleep 3; pkill -f 'work050L.tsv 4 . ' ; sleep 2
for t in $(ls $RL | sed -n 's/^\(n[0-9]*_[0-9]*\)_o.*/\1/p' | sort -u); do [ -f $RL/$t.done ] || find $RL -maxdepth 1 -name "${t}_*" -delete; done
log $RL "restart at 4 procs: 201..340 then 421..435 (helpers: 341..420, 436..495)"
PROCS=4 $S/band050/drive050Lg.sh 201 340 5 >> $G/pilot050/chain050L_A.log 2>&1
PROCS=4 $S/band050/drive050Lg.sh 421 435 5 >> $G/pilot050/chain050L_A.log 2>&1
log $RL "this container's share done"
