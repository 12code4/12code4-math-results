#!/bin/bash
# c = 2/3 band check below n0 = 356 ((2/3) n^2 <= M < 0.7 n^2; S33: D3Lv 356): cert.c (unchanged, as committed in
# 88fd6a02) on work067.tsv (worklist067.py 067).  Modelled on pilot070/drive070.sh.
# usage: drive067.sh [nlo nhi width]      defaults: 15 355 25   (n-blocks [a, a+width-1], 4 offsets = stride 4 per block)
# Resumable: a block with a .done marker in the run dir is skipped; an interrupted block is rerun from scratch.
# Outputs: /path/to/runs/pilot067/run/n<a>_<b>_o<o>.txt/.err, wall.txt (RUN=<dir> overrides the
# run dir, for tests only). Verify with verify067.sh.
set -u
NLO=${1:-15}; NHI=${2:-355}; W=${3:-25}
SRC=/path/to/erdos-708/src/hall_dec3/below_n0
D=/path/to/runs/pilot067
L=$D/work067.tsv; R=${RUN:-$D/run}
LSHA=27de807665d0d9444101a2db04e2188664ad9c07bff68ef699d054f17463a8b3     # work067.tsv (156,034 lines)
CSHA=411619e307a9556a90918825e340460da3e0361bdfe49c60e166b8c6ae595cf4     # pilot090/cert.c at 88fd6a02
echo "$LSHA  $L" | sha256sum -c --quiet || { echo "work067.tsv hash mismatch: regenerate with worklist067.py 067"; exit 1; }
echo "$CSHA  $SRC/pilot090/cert.c" | sha256sum -c --quiet || { echo "cert.c differs from 88fd6a02"; exit 1; }
BIN=$(mktemp -d); gcc -O2 -o $BIN/cert $SRC/pilot090/cert.c || exit 1
mkdir -p $R
echo "START $NLO..$NHI width $W $(date -u +%FT%TZ) host $(hostname) cores $(nproc)" >> $R/wall.txt
for ((a=NLO; a<=NHI; a+=W)); do
  b=$((a+W-1)); [ $b -gt $NHI ] && b=$NHI
  tag=n${a}_${b}
  [ -f $R/$tag.done ] && continue
  s=$(date +%s)
  for o in 0 1 2 3; do nice -n 19 $BIN/cert $L 4 $o $a $b > $R/${tag}_o$o.txt 2> $R/${tag}_o$o.err & done; wait
  echo "$tag wall $(( $(date +%s)-s )) s $(date -u +%FT%TZ)" >> $R/wall.txt
  touch $R/$tag.done
done
echo "ALL $NLO..$NHI done $(date -u +%FT%TZ)" >> $R/wall.txt
rm -rf $BIN
