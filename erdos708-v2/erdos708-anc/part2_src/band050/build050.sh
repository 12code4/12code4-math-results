#!/bin/bash
# band050: build work050.tsv with worklist050.py in n-chunks, ONE process at a time, nice 19, each chunk capped at 30 min
# (timeout 1790; a chunk that hits the cap is logged rc 124 and must be re-split), then concatenate in n order and record
# the sha256.  Done chunks (.done marker) are skipped.  OUT=<dir> overrides the output dir (reproduction runs).
# usage: build050.sh [chunk ...]   chunks "lo:hi"; default: the full list 15..596 in the chunks below
set -e
SRC=/path/to/erdos-708/src/hall_dec3/band050
D=${OUT:-/path/to/runs/pilot050}; P=$D/parts; mkdir -p $P
ALL="15:299 300:449 450:489 490:519 520:549 550:574 575:596"
CH=${*:-$ALL}
for ch in $CH; do lo=${ch%:*}; hi=${ch#*:}
  [ -f $P/w_${lo}_${hi}.done ] && continue
  s=$(date +%s)
  timeout 1790 nice -n 19 python3 -B $SRC/worklist050.py $P/w_${lo}_${hi}.tsv $P/t_${lo}_${hi}.tsv $lo $hi > $P/log_${lo}_${hi}.txt 2>&1 && rc=0 || rc=$?
  echo "chunk $lo..$hi rc $rc $(( $(date +%s) - s )) s $(date -u +%FT%TZ)" >> $D/build.log
  [ $rc -eq 0 ] && touch $P/w_${lo}_${hi}.done || exit 1
done
if [ $# -eq 0 ]; then
  : > $D/work050.tsv; : > $D/thr050.tsv
  for ch in $ALL; do lo=${ch%:*}; hi=${ch#*:}
    cat $P/w_${lo}_${hi}.tsv >> $D/work050.tsv
    if [ ! -s $D/thr050.tsv ]; then cat $P/t_${lo}_${hi}.tsv >> $D/thr050.tsv; else grep -v '^#' $P/t_${lo}_${hi}.tsv >> $D/thr050.tsv; fi
  done
  (cd $D && sha256sum work050.tsv thr050.tsv > SHA256SUMS.txt; wc -l work050.tsv >> build.log; cat SHA256SUMS.txt >> build.log)
fi
