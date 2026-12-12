#!/bin/bash
# Negative control of the coverage pipeline (cov_struct.py + cov_eval.py) on work060y: three deliberately broken
# copies of the list must each produce NOT-CONFIRMED claims.
#   (a) delete the point (250, 39754)          -> CNT at n = 250 dropped one feasible M too early
#   (b) clear bit 16 (D2n) at (226, 30712)     -> D2n at n = 226 dropped one feasible M too early
#   (c) delete the first listed point of n=226 -> every open type dropped at (226, 30646)
# usage: bash problems/erdos-708/src/hall_dec3/checker_cov/mut_test.sh TMPDIR      (about 1 min, nice 19)
set -e
HERE="$(cd "$(dirname "$0")" && pwd)"
OUT="$HERE/../../../results/hall_dec3/checker_cov"
L=/path/to/runs/pilot060/work060y.tsv
T="$1"; [ -n "$T" ] || { echo "usage: $0 TMPDIR"; exit 1; }
rm -rf "$T/a" "$T/b" "$T/c"; mkdir -p "$T/a" "$T/b" "$T/c"
python3 - "$L" "$T" <<'PY'
import sys
L, T = sys.argv[1], sys.argv[2]
lines = open(L).read().splitlines(True)
first226 = next(i for i, l in enumerate(lines) if l.startswith('226\t'))
fa, fb, fc = (open('%s/%s/list.tsv' % (T, m), 'w') for m in 'abc')
for i, l in enumerate(lines):
    p = l.split()
    if (p[0], p[1]) != ('250', '39754'): fa.write(l)
    fb.write('%s\t%s\t%d\n' % (p[0], p[1], int(p[2]) & ~16) if (p[0], p[1]) == ('226', '30712') else l)
    if i != first226: fc.write(l)
PY
for m in a b c; do
  echo "== mutation $m: list diff"; diff "$L" "$T/$m/list.tsv" || true
  nice -n 19 python3 -B "$HERE/cov_struct.py" 060 "$T/$m/list.tsv" "$T/$m" --test-nosha > /dev/null
  diff "$OUT/claims_060.tsv" "$T/$m/claims_060.tsv" > "$T/$m/d.txt" || true
  echo "== claims changed"; cat "$T/$m/d.txt"
  (head -1 "$T/$m/claims_060.tsv"; grep '^>' "$T/$m/d.txt" | sed 's/^> //') > "$T/$m/c.tsv"
  nice -n 19 python3 -B "$HERE/cov_eval.py" 060 "$T/$m/c.tsv" "$T/$m/e.tsv"
  echo "== evaluation of the changed claims"; cut -f1-5 "$T/$m/e.tsv"
done
