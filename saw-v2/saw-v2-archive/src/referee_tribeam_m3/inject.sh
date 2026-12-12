#!/usr/bin/env bash
# Over-count controls (referee, machine 3): four deliberately broken copies of bridges_tri.c's BEAM
# section, built outside the repo.  Each must be caught (a) by the beam self-test and (b), with the
# self-test's die() disabled (".nst" binaries), by the referee comparisons (cmp_m3.py).
#   dropzero : the empty state is not dropped after the last column (translates counted again)
#   compexp  : completions weighted 2 x^(k-1) instead of 2 x^k (k >= 2)
#   stale    : inactive output slots are not zeroed (stale values of an earlier stage stay active)
#   merge    : a subtle one: every merge of two moves into one target adds 1e-9 too much (relative)
# Usage: bash inject.sh SRC.c OUTPREFIX   -> OUTPREFIX.{dropzero,compexp,stale,merge}{,.nst}
set -euo pipefail
src=$1; out=$2
mk() {  # name sed-expression
  sed -e "$2" "$src" > "$out.$1.c"
  cmp -s "$src" "$out.$1.c" && { echo "injection $1 did not apply"; exit 1; }
  gcc -O2 -fopenmp -frounding-math -o "$out.$1" "$out.$1.c" -lm
  sed -e 's/if (!ok) die("beam rounding self-test failed");/(void)0;/' "$out.$1.c" > "$out.$1.nst.c"
  cmp -s "$out.$1.c" "$out.$1.nst.c" && { echo "self-test bypass did not apply"; exit 1; }
  gcc -O2 -fopenmp -frounding-math -o "$out.$1.nst" "$out.$1.nst.c" -lm
}
mk dropzero 's/const int dropzero = (c == L - 1);/const int dropzero = 0;/'
mk compexp  's/{ tot += xp \* t\[0\]\[k\]; xp \*= x; }/{ tot += xp * t[0][k]; if (k) xp *= x; }/'
mk stale    's/for (size_t j = d; j < cp; j++) ov\[j \* nd\] = 0.0;   \/\* inactive slots \*\//\/\* stale \*\//'
mk merge    's/ov\[(size_t)(q - 1) \* nd + j\] += bv\[j\]; break; }/ov[(size_t)(q - 1) * nd + j] += bv[j] * (1 + 1e-9); break; }/'
echo built
