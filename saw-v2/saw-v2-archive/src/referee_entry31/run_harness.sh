#!/usr/bin/env bash
# Referee of Entry 31 (Claude, 2026-11-26): lean_harness on kagome at the Entry 31 x, one core, <= 4 GB.
# Usage (repo root): run_harness.sh LH OUTDIR
set -u
LH=$1; OUT=$2
LAT=problems/saw/src/lattices/kagome36.lat
X=0x1.918dd72e66079p-2
ulimit -v 4000000
for i in 0 1 2; do
  $LH $LAT 1 1 1 -1 $i 1 14 $X 26 > $OUT/harness_i${i}_W1-14.txt 2>&1
  $LH $LAT 1 1 1 -1 $i 15 18 $X 0 > $OUT/harness_i${i}_W15-18.txt 2>&1
done
$LH $LAT 1 1 1 -1 2 19 19 $X 0 20 > $OUT/harness_i2_W19.txt 2>&1
echo "## done $(date -u +%FT%TZ)" >> $OUT/harness_i2_W19.txt
