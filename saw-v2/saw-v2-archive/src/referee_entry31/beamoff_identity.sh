#!/usr/bin/env bash
# Referee of Entry 31 (Claude, 2026-11-26): beam-off byte identity of bridges_per.c, pre-c86b3b2 (dccfd29)
# against HEAD (0d6e840 source).  Usage: beamoff_identity.sh BASE_BPER HEAD_BPER LATDIR WORKDIR
# Every non-beam mode is run with both binaries (1 thread, <= 4 GB); outputs compared after removing
# timing fields only.
set -u
B0=$1; B1=$2; L=$3; WD=$4
X=0x1.918dd72e66079p-2
ulimit -v 4000000
cd "$WD" || exit 1
n=0
run() {
  n=$((n+1))
  "$B0" "$@" --threads 1 > o${n}_base.txt 2>&1
  "$B1" "$@" --threads 1 > o${n}_head.txt 2>&1
  sed -E 's/\([0-9.]+s\)//g; s/total [0-9.]+s//' o${n}_base.txt > a.txt
  sed -E 's/\([0-9.]+s\)//g; s/total [0-9.]+s//' o${n}_head.txt > b.txt
  if cmp -s a.txt b.txt; then echo "IDENT [$(wc -l < a.txt) lines] $*"; else echo "DIFF $*"; diff a.txt b.txt | head; fi
}
run $L/kagome36.lat 1 1 1 -1 --cert 14 $X
run $L/kagome36.lat 1 1 1 -1 --topskip 2 --cert 14 $X
run $L/kagome36.lat 1 1 1 -1 --sym 0 1 1 0 --cert 13 $X
run $L/kagome36.lat 1 1 1 -1 --series 9 40
run $L/kagome36.lat 1 1 1 -1 --struct 14
run $L/kagome36.lat 1 1 1 -1 --dual 13 $X
run $L/kagome36.lat 1 1 1 -1 --selftest --run 12 2.55
for lat in $L/*.lat; do
  run $lat 1 1 1 -1 --cert 8 0.38
done
