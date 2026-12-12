#!/bin/bash
# Band check for 0.55 n^2 <= M < 0.6 n^2 below the band start (notes/band055-claude-2026-12-04.md): cert.c (unchanged,
# as committed in 88fd6a02) on work055.tsv (made by worklist055.py).  Modelled on below_n0/pilot060/drive060.sh (not
# edited: it is in use by the 0.6 run).
# usage: drive055.sh [nlo nhi width]   defaults: 15 NHI 25  (n-blocks [a, a+width-1]; 4 processes, line offsets 0..3 mod 4)
# Resumable: a block with a .done marker in the run dir is skipped; an interrupted block is rerun from scratch.
# Outputs: /path/to/runs/pilot055/run055/n<a>_<b>_o<o>.txt/.err, wall.txt (RUN=<dir> overrides
# the run dir, for tests only).  Verify with verify055.sh.  PROCS=<k> runs k offsets at a time (default 4; the list is
# always split mod 4, so verify055.sh is the same either way).
# Cost: see the note, s.5 (pilot055): blocks near the top of the list are slow, so narrow blocks there.
set -u
NDEF=517; LSHA=7a3808be587537aabcdb714f4957ce123c222096b2f658d5804c127b175eed89    # work055.tsv
NLO=${1:-15}; NHI=${2:-$NDEF}; W=${3:-25}; P=${PROCS:-4}
SRC=/path/to/erdos-708/src/hall_dec3/below_n0
D=/path/to/runs/pilot055
L=$D/work055.tsv; R=${RUN:-$D/run055}
CSHA=411619e307a9556a90918825e340460da3e0361bdfe49c60e166b8c6ae595cf4     # pilot090/cert.c at 88fd6a02
echo "$LSHA  $L" | sha256sum -c --quiet || { echo "work055.tsv hash mismatch: regenerate with band055/build055.sh"; exit 1; }
echo "$CSHA  $SRC/pilot090/cert.c" | sha256sum -c --quiet || { echo "cert.c differs from 88fd6a02"; exit 1; }
BIN=$(mktemp -d); gcc -O2 -o $BIN/cert $SRC/pilot090/cert.c || exit 1
mkdir -p $R
echo "START list 055 $NLO..$NHI width $W procs $P $(date -u +%FT%TZ) host $(hostname) cores $(nproc)" >> $R/wall.txt
for ((a=NLO; a<=NHI; a+=W)); do
  b=$((a+W-1)); [ $b -gt $NHI ] && b=$NHI
  tag=n${a}_${b}
  [ -f $R/$tag.done ] && continue
  s=$(date +%s)
  for o in 0 1 2 3; do
    nice -n 19 $BIN/cert $L 4 $o $a $b > $R/${tag}_o$o.txt 2> $R/${tag}_o$o.err &
    while [ $(jobs -rp | wc -l) -ge $P ]; do wait -n; done
  done; wait
  echo "$tag wall $(( $(date +%s)-s )) s $(date -u +%FT%TZ)" >> $R/wall.txt
  touch $R/$tag.done
done
echo "ALL $NLO..$NHI done $(date -u +%FT%TZ)" >> $R/wall.txt
rm -rf $BIN
