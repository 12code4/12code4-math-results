#!/bin/bash
# SUPERSEDED by pool050L.sh (Entry 289): do not rerun.
# Resume this container's share after the container was reclaimed (Dec 6 ~01:15 UTC), then help S4 from the top down.
# 1. run055 n = 420..434 at 4 processes (drive055c2.sh, resumable).
# 2. strip (work050L) n = 201..340 (blocks to n241_245 done), then 421..435, at 4 processes (drive050Lg.sh, resumable).
# 3. S4's range 436..495 from the top down, in the main run dir run050L: before each block, skip it if a .done exists in
#    run050L or run050L_h436; stop if S4 has started it (output files in run050L_h436 without .done). A claim file
#    run050L/<tag>.claim marks the block as taken so S4 can skip it.
G=/path/to/runs; R55=$G/cert2/run055; RL=$G/pilot050/run050L; H=$G/pilot050/run050L_h436
S=/path/to/erdos-708/src/hall_dec3
log(){ echo "REBAL5 $* $(date -u +%FT%TZ)" >> $1/wall.txt; }
log $R55 "container reclaimed; resuming 420..434"
(cd $S/band055 && PROCS=4 ./drive055c2.sh 420 434 5 >> $R55/driver.log 2>&1)
log $RL "resuming strip share 201..340 then 421..435 at 4 procs"
PROCS=4 $S/band050/drive050Lg.sh 201 340 5 >> $G/pilot050/chain050L_A.log 2>&1 || exit 1
PROCS=4 $S/band050/drive050Lg.sh 421 435 5 >> $G/pilot050/chain050L_A.log 2>&1 || exit 1
log $RL "own share done; taking S4 blocks from the top down"
for ((a=491; a>=436; a-=5)); do
  tag=n${a}_$((a+4))
  [ -f $RL/$tag.done ] || [ -f $H/$tag.done ] && continue
  ls $H/${tag}_o*.txt >/dev/null 2>&1 && { log $RL "met S4 at $tag; stopping"; break; }
  touch $RL/$tag.claim; log $RL "claimed $tag"
  PROCS=4 $S/band050/drive050Lg.sh $a $((a+4)) 5 >> $G/pilot050/chain050L_A.log 2>&1 || exit 1
done
log $RL "rebal5 finished"
