#!/usr/bin/env bash
# Re-decide one shard of the Part A K lines with the independent checker, one part file per 1800 s, until done.
# Usage: run_shard.sh S LINE_TIMEOUT OUTDIR   (run from verify-g7/partA)
set -u
S=$1; TO=$2; OUT=$3
mkdir -p "$OUT"
while true; do
  r=$(nice -n 19 python3 lab/src/refg7m_redecide_m2_claude.py --cert results/list/todo.cert.txt.gz \
      --ids results/list/shard$S.ids --exe bin/refg7m_exact --out "$OUT/shard$S" \
      --seed $((100+S)) --cap 1000000000000 --budget 1800 --line-timeout "$TO" 2>&1)
  echo "$(date -u +%FT%TZ) $r" >> "$OUT/shard$S.runlog"
  case "$r" in *"ALL DONE"*) break;; *"not understood"*|*Traceback*|*"sys.exit"*) break;; esac
done
