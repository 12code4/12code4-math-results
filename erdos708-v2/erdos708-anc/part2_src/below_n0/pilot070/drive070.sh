#!/bin/bash
# c = 0.7 band check below n0 = 479 (0.7 n^2 <= M < 0.77 n^2): cert.c (unchanged, as committed in 88fd6a02) on work070.tsv.
# usage: drive070.sh [nlo nhi width]      defaults: 15 478 25   (n-blocks [a, a+width-1], 4 offsets = stride 4 per block)
# Resumable: a block with a .done marker in the run dir is skipped; an interrupted block is rerun from scratch.
# Outputs: /path/to/runs/pilot070/run/n<a>_<b>_o<o>.txt/.err, wall.txt. Verify with verify070.sh.
set -u
NLO=${1:-15}; NHI=${2:-478}; W=${3:-25}
SRC=/path/to/erdos-708/src/hall_dec3/below_n0
D=/path/to/runs/pilot070
L=$D/work070.tsv; R=$D/run
LSHA=e8ecda8c6abc13358d172ca6be3e0d76375e71f1abd33cb6d8f3ed77c26b4b23     # work070.tsv (625,480 lines)
CSHA=411619e307a9556a90918825e340460da3e0361bdfe49c60e166b8c6ae595cf4     # pilot090/cert.c at 88fd6a02
echo "$LSHA  $L" | sha256sum -c --quiet || { echo "work070.tsv hash mismatch: regenerate with worklist070.py"; exit 1; }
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
