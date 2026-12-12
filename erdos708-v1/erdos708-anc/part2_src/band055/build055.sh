#!/bin/bash
# band055: build work055.tsv with worklist055.py in n-chunks (one core, nice 19, each chunk one process well under 30 min),
# then concatenate in n order and record the sha256.  OUT=<dir> overrides the output dir (reproduction runs).
# usage: build055.sh [chunk ...]   chunks "lo:hi"; default: the full list 15..517 in the chunks below
set -e
SRC=/path/to/erdos-708/src/hall_dec3/band055
D=${OUT:-/path/to/runs/pilot055}; P=$D/parts; mkdir -p $P
CH=${*:-"15:121 122:289 290:339 340:379 380:409 410:439 440:464 465:489 490:517"}
for ch in $CH; do lo=${ch%:*}; hi=${ch#*:}
  [ -f $P/w_${lo}_${hi}.done ] && continue
  s=$(date +%s)
  nice -n 19 python3 -B $SRC/worklist055.py $P/w_${lo}_${hi}.tsv $P/t_${lo}_${hi}.tsv $lo $hi > $P/log_${lo}_${hi}.txt 2>&1 && rc=0 || rc=$?
  echo "chunk $lo..$hi rc $rc $(( $(date +%s) - s )) s $(date -u +%FT%TZ)" >> $D/build.log
  [ $rc -eq 0 ] && touch $P/w_${lo}_${hi}.done || exit 1
done
if [ $# -eq 0 ]; then
  : > $D/work055.tsv; : > $D/thr055.tsv
  for ch in $CH; do lo=${ch%:*}; hi=${ch#*:}
    cat $P/w_${lo}_${hi}.tsv >> $D/work055.tsv
    if [ ! -s $D/thr055.tsv ]; then cat $P/t_${lo}_${hi}.tsv >> $D/thr055.tsv; else grep -v '^#' $P/t_${lo}_${hi}.tsv >> $D/thr055.tsv; fi
  done
  (cd $D && sha256sum work055.tsv thr055.tsv > SHA256SUMS.txt; wc -l work055.tsv >> build.log; cat SHA256SUMS.txt >> build.log)
fi
