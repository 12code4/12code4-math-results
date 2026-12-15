#!/bin/bash
# Erdos #708, g(9) <= 12, middle band: resumable worker for g9mid_search_claude.c (2026-12-13, Claude).
# usage: run_mid_search_claude.sh BIN OUTDIR Mlo Mhi
# Start up to 2 workers on the same OUTDIR; each claims one M at a time (atomic mkdir), largest M
# first, and writes OUTDIR/m/leaves_M.txt, OUTDIR/m/stats_M.txt; OUTDIR/m/done_M marks completion.
# A claimed M without done_M (killed worker) is redone after removing OUTDIR/claim/M.
set -u
BIN=$1; OUT=$2; LO=$3; HI=$4
mkdir -p "$OUT/m" "$OUT/claim"
for ((M = HI; M >= LO; M--)); do
  [ -e "$OUT/m/done_$M" ] && continue
  mkdir "$OUT/claim/$M" 2>/dev/null || continue
  s=$(date +%s.%N)
  "$BIN" "$M" "$M" > "$OUT/m/leaves_$M.txt" 2> "$OUT/m/stats_$M.txt"
  rc=$?
  e=$(date +%s.%N)
  if [ $rc -ne 0 ]; then echo "M=$M rc=$rc" >> "$OUT/errors.txt"; continue; fi
  printf "M=%d wall=%.2f host=%s\n" "$M" "$(echo "$e - $s" | bc)" "$(hostname)" >> "$OUT/m/stats_$M.txt"
  touch "$OUT/m/done_$M"
done
