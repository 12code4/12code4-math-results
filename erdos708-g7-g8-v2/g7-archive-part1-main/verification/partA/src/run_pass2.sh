#!/usr/bin/env bash
# Pass 2: re-decide the pass-1 timeouts with NO per-line time limit.
# Usage: run_pass2.sh G   (run from verify-g7/partA; ids in results/pass2/gG.ids)
set -u
G=$1; OUT=results/pass2
while true; do
  r=$(nice -n 19 python3 lab/src/refg7m_redecide_m2_claude.py --cert results/list/todo.cert.txt.gz \
      --ids $OUT/g$G.ids --exe bin/refg7m_exact --out "$OUT/g$G" \
      --seed $((200+G)) --cap 1000000000000000 --budget 1800 --line-timeout 0 2>&1)
  echo "$(date -u +%FT%TZ) $r" >> "$OUT/g$G.runlog"
  case "$r" in *"ALL DONE"*) break;; *"not understood"*|*Traceback*|*"sys.exit"*) break;; esac
done
