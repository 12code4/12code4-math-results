#!/bin/bash
# Bridge run (JOURNAL Entry Q1 s.4 (ii)): band055/cert2.c (hash-checked) on the infeasible-M lists made by
# worklist_bridge.py.  Same layout as band055/drive055c2.sh: n-blocks, offsets mod 4, .done markers (resumable; an
# interrupted block is rerun from scratch).  Outputs in /path/to/runs/bridge/run<band>/.
# usage: drive_bridge.sh band [nlo nhi width]     band in 060 065 067 070 077 090; PROCS=<k> (default 4)
set -u
B=${1:?band}; NLO=${2:-15}; NHI=${3:-1300}; W=${4:-25}; P=${PROCS:-4}
SRC=/path/to/erdos-708/src/hall_dec3
D=/path/to/runs/bridge
L=$D/bridge$B.tsv; R=${RUN:-$D/run$B}
grep "  bridge$B.tsv\$" $D/SHA256SUMS.txt | (cd $D && sha256sum -c --quiet) || { echo "bridge$B.tsv hash mismatch: rebuild with worklist_bridge.py $B"; exit 1; }
CSHA=569a2913dcc13012c1787b248b5d0770098df0c7e67406c7a947719dc34dd99b
echo "$CSHA  $SRC/band055/cert2.c" | sha256sum -c --quiet || { echo "cert2.c differs"; exit 1; }
BIN=$(mktemp -d); gcc -O2 -o $BIN/cert2 $SRC/band055/cert2.c || exit 1
mkdir -p $R
echo "START bridge $B $NLO..$NHI width $W procs $P $(date -u +%FT%TZ) host $(hostname) cores $(nproc)" >> $R/wall.txt
for ((a=NLO; a<=NHI; a+=W)); do
  b=$((a+W-1)); [ $b -gt $NHI ] && b=$NHI
  tag=n${a}_${b}
  [ -f $R/$tag.done ] && continue
  awk -v a=$a -v b=$b '$1>=a && $1<=b {f=1; exit} END {exit !f}' $L || { touch $R/$tag.done; continue; }
  s=$(date +%s)
  for o in 0 1 2 3; do
    nice -n 19 $BIN/cert2 $L 4 $o $a $b > $R/${tag}_o$o.txt 2> $R/${tag}_o$o.err &
    while [ $(jobs -rp | wc -l) -ge $P ]; do wait -n; done
  done; wait
  echo "$tag wall $(( $(date +%s)-s )) s $(date -u +%FT%TZ)" >> $R/wall.txt
  touch $R/$tag.done
done
echo "ALL $NLO..$NHI done $(date -u +%FT%TZ)" >> $R/wall.txt
rm -rf $BIN
