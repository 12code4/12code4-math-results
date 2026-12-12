#!/bin/bash
# Checker coverage of work065y / work060y: one command, resumable, one core at nice 19.
#   bash problems/erdos-708/src/hall_dec3/checker_cov/run_all.sh [065|060|both]
# Reads the lists (read-only) from /path/to/runs/pilot060/ (sha256 asserted in cov_struct.py),
# writes to problems/erdos-708/results/hall_dec3/checker_cov/.  Runtime [measured]: struct 2 s + 10 s, eval about
# 70 s per band on one core (final run).
set -e
HERE="$(cd "$(dirname "$0")" && pwd)"
OUT="$HERE/../../../results/hall_dec3/checker_cov"
L=/path/to/runs/pilot060
mkdir -p "$OUT"
B="${1:-both}"; [ "$B" = both ] && B="065 060"
for bb in $B; do
  nice -n 19 python3 -B "$HERE/cov_struct.py" "$bb" "$L/work${bb}y.tsv" "$OUT"
  nice -n 19 python3 -B "$HERE/cov_eval.py" "$bb" "$OUT/claims_${bb}.tsv" "$OUT/eval_${bb}.tsv" --prev
  nice -n 19 python3 -B "$HERE/summary.py" "$bb" "$OUT" | tee "$OUT/summary_${bb}.txt"
done
