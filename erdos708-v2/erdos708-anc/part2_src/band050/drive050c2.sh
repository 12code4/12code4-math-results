#!/bin/bash
# band050 copy of band055/drive055c2.sh for work050.tsv: same blocks, offsets (mod 4), .done
# markers and output layout, but runs band055/cert2.c (hash-checked below) instead of pilot090/cert.c.  cert2 prints the
# same line as cert.c at every compared point (note, section 3), so verify055.sh checks a cert2 run unchanged:
#   RUN=<run dir> band050/verify050.sh  (band050's copy of verify055.sh)
# usage: drive050c2.sh [nlo nhi width]   defaults: 15 596 25; PROCS=<k> runs k offsets at a time (default 4)
# Resumable: a block with a .done marker in the run dir is skipped; an interrupted block is rerun from scratch.
# Cost [heuristic]: results/hall_dec3/band050/pilot/estimate050.txt, notes/band050-claude-2026-12-05.md.
set -u
NDEF=596; LSHA=26786e2938dfdf236834bcc5ef13b2cb2aeb94f87d53f5ce5a8a4f662ea0b04b    # work050.tsv (written by the band050 build)
CSHA=569a2913dcc13012c1787b248b5d0770098df0c7e67406c7a947719dc34dd99b               # band055/cert2.c
NLO=${1:-15}; NHI=${2:-$NDEF}; W=${3:-25}; P=${PROCS:-4}
SRC=/path/to/erdos-708/src/hall_dec3/band055
D=/path/to/runs/pilot050
L=$D/work050.tsv; R=${RUN:-/path/to/runs/pilot050/run050}
echo "$LSHA  $L" | sha256sum -c --quiet || { echo "work050.tsv hash mismatch: regenerate with band050/build050.sh"; exit 1; }
echo "$CSHA  $SRC/cert2.c" | sha256sum -c --quiet || { echo "cert2.c differs from the version of notes/cert2-claude-2026-12-05.md"; exit 1; }
BIN=$(mktemp -d); gcc -O2 -o $BIN/cert2 $SRC/cert2.c || exit 1
mkdir -p $R
echo "START list 050 (cert2) $NLO..$NHI width $W procs $P $(date -u +%FT%TZ) host $(hostname) cores $(nproc)" >> $R/wall.txt
for ((a=NLO; a<=NHI; a+=W)); do
  b=$((a+W-1)); [ $b -gt $NHI ] && b=$NHI
  tag=n${a}_${b}
  [ -f $R/$tag.done ] && continue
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
