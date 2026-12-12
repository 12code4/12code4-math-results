#!/bin/bash
# lever050: cntlev.py on every n of [400, 596], in chunks of 20 n, one process at a time, nice 19, timeout 1790 s each.
cd /path/to/erdos-708
for a in $(seq 400 20 580); do
  b=$((a+19)); [ $b -gt 596 ] && b=596
  OUT=results/hall_dec3/lever050/cntlev_${a}_${b}.tsv; rm -f $OUT
  t0=$(date +%s); nice -19 timeout 1790 python3 src/hall_dec3/lever050/cntlev.py $OUT $a $b; echo "chunk $a-$b exit $? $(( $(date +%s) - t0 )) s"
done
echo ALLDONE
