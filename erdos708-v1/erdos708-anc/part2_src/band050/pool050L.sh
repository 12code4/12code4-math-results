#!/bin/bash
# Shared work pool for the rest of the n^2/2 strip run on work050L (JOURNAL Entry 289). Every container that is free runs
#   ./pool050L.sh <WORKER>          (WORKER: A, S1, S2, S3, S4, H5, H6, H7, H8)
# the lab branch. It takes 5-wide blocks in a fixed order (most expensive first,
# so the run ends as early as possible), one at a time, each with drive050Lg.sh at 4 processes into the worker's own run
# dir pilot050/run050L_<WORKER> (container A: the main dir run050L). Merging later: copy every run050L_* block file into
# run050L, then verify050Lg.sh 201 495.
# Logs: pilot050/pool050L_<WORKER>.log (start, run, done, FAILED, "no blocks left"); per-block wall times in the run dir wall.txt.
# Claim protocol (no two workers run one block): a block is skipped if a .done for it exists in any pilot050/run050L*
# dir, or if an old fixed-range driver (run050L_h341/_h376/_h401/_h436) has output for it. Otherwise the worker writes claims050L/<tag>.<WORKER>
# and run050L/<tag>.claim (the guard S4's old driver reads), waits 20 s for the shared drive to sync, and keeps the block
# only if its claim is the alphabetically first one for that tag; else it withdraws and moves on.
# REVERSE=1 takes the order backwards (cheapest first); container A uses it because its container has been reset twice.
# Resumable: rerunning with the same WORKER first finishes any block it had claimed but not completed.
set -u
W=${1:?usage: pool050L.sh WORKER}
G=/path/to/runs/pilot050; C=$G/claims050L; mkdir -p $C
S=/path/to/erdos-708/src/hall_dec3/band050
[ "$W" = A ] && R=$G/run050L || R=$G/run050L_$W
ORDER="416 411 421 426 406 431 401 396 391 386 446 381 376 451 371 456 366 361 461 356 351 346 341 466 336 486 481 476 \
331 471 326 321 316 311 306 301 296 291 286 491 281 276 271 266 261 256 251 246"
[ "${REVERSE:-0}" = 1 ] && ORDER=$(echo $ORDER | tr " " "\n" | tac | tr "\n" " ")   # container A: cheapest first (its container is reset often)
log(){ echo "POOL $W $* $(date -u +%FT%TZ)" >> $G/pool050L_$W.log; }   # one log per worker: appends from several machines to one shared file get lost
done_any(){ ls $G/run050L*/$1.done >/dev/null 2>&1; }
log "start, run dir $R, host $(hostname), cores $(nproc)"
for a in $(for t in $C/*.$W; do [ -f "$t" ] && basename $t .$W | sed 's/^n\([0-9]*\)_.*/\1/'; done) $ORDER; do
  tag=n${a}_$((a+4))
  done_any $tag && continue
  ls $G/run050L_h*/${tag}_o0.txt >/dev/null 2>&1 && continue   # an old fixed-range driver (S1-S4) has it
  if [ ! -f $C/$tag.$W ]; then
    ls $C/$tag.* >/dev/null 2>&1 && continue
    echo "$W $(date -u +%FT%TZ)" > $C/$tag.$W; touch $G/run050L/$tag.claim; sleep 20
    first=$(ls $C | grep "^$tag\." | sort | head -1)
    [ "$first" = "$tag.$W" ] || { rm -f $C/$tag.$W; log "lost race for $tag to $first"; continue; }
  fi
  log "run $tag"
  RUN=$R PROCS=4 $S/drive050Lg.sh $a $((a+4)) 5 >> $G/pool050L_$W.out 2>&1 || { log "FAILED $tag (drive050Lg exit $?), stopping"; exit 2; }
  done_any $tag && log "done $tag" || { log "no .done for $tag, stopping"; exit 2; }
done
log "no blocks left"
