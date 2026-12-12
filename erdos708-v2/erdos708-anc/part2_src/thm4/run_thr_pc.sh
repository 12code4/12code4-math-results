#!/usr/bin/env bash
# Local job: piece-SDR threshold map for larger n. Own code only (thr.py + ../gscore.py + ../thm3/real2k.py).
# One process per n, all in parallel (8 processes; 16 threads available). Pure Python, no packages beyond the standard library.
# Expected wall time about 45-55 min (largest n = 224 dominates; n = 80 took 126 s on one cloud core, cost grows roughly like n^3).
set -u
cd "$(dirname "$0")"
PY=${PY:-python3}
OUT=../../../results/hall_dec3/thm4/pc
mkdir -p "$OUT"
COMMIT=$(git rev-parse --short HEAD 2>/dev/null || echo unknown)
for n in 96 112 128 144 160 176 192 224; do
  ( start=$(date +%s)
    $PY thr.py $n 3 1 | grep -E "^(FAIL|SUMMARY)" > "$OUT/thr_$n.txt"
    echo "# n=$n commit=$COMMIT machine=local-PC runtime=$(( $(date +%s) - start ))s cmd='thr.py $n 3 1'" >> "$OUT/thr_$n.txt" ) &
done
wait
grep -h SUMMARY "$OUT"/thr_*.txt
