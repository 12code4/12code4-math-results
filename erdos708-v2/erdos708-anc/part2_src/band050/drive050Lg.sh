#!/bin/bash
# Strip driver for work050L (Entry 284 lever list) with the guarded cert2g.
# Copy of drive050c2.sh with these changes only:
#   - list: /path/to/runs/lever050/work050L.tsv (hash-checked);
#   - program: band055/cert2g.c (cert2.c plus the edge-buffer guard; source and compiled binary hash-checked);
#   - each cert2g process's exit status is recorded (<tag>_o<o>.rc); a block gets its .done marker only if every
#     offset exited 0 (cert2g exits 3 on an edge-buffer overflow instead of truncating);
#   - default range 15..495 (work050L's whole n range); default run dir pilot050/run050L.
# Same blocks, offsets (mod 4), .done markers and output layout as drive050c2.sh; check a run with verify050Lg.sh.
# usage: drive050Lg.sh [nlo nhi width]   defaults: 15 495 25; PROCS=<k> runs k offsets at a time (default 4)
# Resumable: a block with a .done marker in the run dir is skipped; an interrupted or failed block is rerun from scratch.
# The compiled binary's hash is that of gcc 13.3.0 -O2 (cloud container); with another compiler set ALLOW_BIN_MISMATCH=1.
# Cost [heuristic]: results/hall_dec3/lever050/cost.txt (~206 core-h), notes/lever050-claude-2026-12-05.md.
set -u
NDEF=495; LSHA=1a82c6903d44fa79ff4a98c7e32e4848d36de77535a7f21722390b7d41335756   # lever050/work050L.tsv
CSHA=732952f1b344fa1ccc4aee8f202102fb783425b1eb81180a9bb7f03705cf3cae               # band055/cert2g.c
BSHA=1bfb9f5fc661bf13f6b47162acae22c60692831b2044029075ffcd63c4ea7e38               # gcc 13.3.0 -O2 build of cert2g.c
NLO=${1:-15}; NHI=${2:-$NDEF}; W=${3:-25}; P=${PROCS:-4}
SRC=/path/to/erdos-708/src/hall_dec3/band055
L=/path/to/runs/lever050/work050L.tsv; R=${RUN:-/path/to/runs/pilot050/run050L}
echo "$LSHA  $L" | sha256sum -c --quiet || { echo "work050L.tsv hash mismatch (see notes/lever050-claude-2026-12-05.md)"; exit 1; }
echo "$CSHA  $SRC/cert2g.c" | sha256sum -c --quiet || { echo "cert2g.c differs from the version of results/hall_dec3/band055/cert2g_check.txt"; exit 1; }
BIN=$(mktemp -d); gcc -O2 -o $BIN/cert2g $SRC/cert2g.c || exit 1
if ! echo "$BSHA  $BIN/cert2g" | sha256sum -c --quiet; then
  [ "${ALLOW_BIN_MISMATCH:-0}" = 1 ] || { echo "compiled cert2g hash differs from $BSHA (other compiler?); set ALLOW_BIN_MISMATCH=1 to proceed"; rm -rf $BIN; exit 1; }
  echo "NOTE compiled cert2g hash $(sha256sum < $BIN/cert2g | cut -c1-64) (ALLOW_BIN_MISMATCH=1)"
fi
mkdir -p $R
echo "START list 050L (cert2g) $NLO..$NHI width $W procs $P $(date -u +%FT%TZ) host $(hostname) cores $(nproc) bin $(sha256sum < $BIN/cert2g | cut -c1-16)" >> $R/wall.txt
for ((a=NLO; a<=NHI; a+=W)); do
  b=$((a+W-1)); [ $b -gt $NHI ] && b=$NHI
  tag=n${a}_${b}
  [ -f $R/$tag.done ] && continue
  s=$(date +%s); rm -f $R/${tag}_o?.rc
  for o in 0 1 2 3; do
    ( nice -n 19 $BIN/cert2g $L 4 $o $a $b > $R/${tag}_o$o.txt 2> $R/${tag}_o$o.err; echo $? > $R/${tag}_o$o.rc ) &
    while [ $(jobs -rp | wc -l) -ge $P ]; do wait -n; done
  done; wait
  ok=1; for o in 0 1 2 3; do [ "$(cat $R/${tag}_o$o.rc 2>/dev/null)" = 0 ] || ok=0; done
  if [ $ok = 1 ]; then
    echo "$tag wall $(( $(date +%s)-s )) s $(date -u +%FT%TZ)" >> $R/wall.txt; touch $R/$tag.done
  else
    echo "$tag FAILED (nonzero exit; see ${tag}_o*.err) $(date -u +%FT%TZ)" >> $R/wall.txt
    echo "block $tag failed: a cert2g process exited nonzero (see $R/${tag}_o*.err); stopping"; rm -rf $BIN; exit 2
  fi
done
echo "ALL $NLO..$NHI done $(date -u +%FT%TZ)" >> $R/wall.txt
rm -rf $BIN
