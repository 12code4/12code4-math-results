#!/bin/bash
# Erdos #708: brute-force validation of g9mid_search_claude.c (2026-12-13, Claude).
# Same worlds and checker as small-search/validation.txt: brute-force data from
# g9small_brute_claude.py (exact max-window h of every k-set with max <= Mmax, by hexact max),
# local g-table = brute-force maxima G_k(Mmax); the search runs on M in [4, Mmax] with and
# without saturation; g9small_validate_claude.py checks that every Bad set (h >= T+1) is a
# -nosat leaf and every saturated Bad set is a leaf of the default run.
# usage: g9mid_validate_claude.sh BIN BRUTEDIR18 BRUTEDIR26 OUTFILE
set -u
BIN=$1; B18=$2; B26=$3; OUT=$4
D=$(dirname "$0"); TMP=$(mktemp -d)
world() {   # tag Mmax n gtable T brutedir [extra options]
  local tag=$1 Mm=$2 n=$3 g=$4 T=$5 bd=$6; shift 6
  "$BIN" 4 "$Mm" -n "$n" -T "$T" -g "$g" "$@" > "$TMP/ls.txt" 2>/dev/null
  "$BIN" 4 "$Mm" -n "$n" -T "$T" -g "$g" -nosat "$@" > "$TMP/ln.txt" 2>/dev/null
  local r
  r=$(python3 -I "$D/g9small_validate_claude.py" "$bd/maxh_k$n.txt" "$T" "$TMP/ls.txt" "$TMP/ln.txt" 4 "$Mm" | tr '\n' ' ')
  echo "$tag world Mmax=$Mm n=$n g=$g opts=[$*] | $r" >> "$OUT"
}
echo "# g9mid validation, binary $BIN, $(date -u)" >> "$OUT"
for T in 3 4 5 6 7; do world "" 18 5 1,2,3,4 $T "$B18"; done
for T in 3 4 5 6 7 8; do world "" 18 6 1,2,3,4,6 $T "$B18"; done
for T in 3 4 5 6 7 8 9; do world "" 18 7 1,2,3,4,6,7 $T "$B18"; done
for T in 3 4 5 6 7 8 9 10; do world "" 18 8 1,2,3,4,6,7,8 $T "$B18"; done
for T in 3 4 5 6 7 8 9 10 11; do world "" 18 9 1,2,3,4,6,7,8,9 $T "$B18"; done
for T in 3 4 5 6; do world "" 26 5 1,2,3,5 $T "$B26"; done
echo "# mutation tests (must FAIL)" >> "$OUT"
world MUT1 26 5 1,2,3,5 4 "$B26" -mut1
world MUT1 26 5 1,2,3,5 5 "$B26" -mut1
world MUT1 18 9 1,2,3,4,6,7,8,9 8 "$B18" -mut1
world BADG 26 5 1,2,3,4 5 "$B26"
for T in 6 7 8 9; do world MUTH3 18 9 1,2,3,4,6,7,8,9 $T "$B18" -muth3; done
for T in 4 5; do world MUTH3 26 5 1,2,3,5 $T "$B26" -muth3; done
for T in 6 7 8 9; do world MUTFR 18 9 1,2,3,4,6,7,8,9 $T "$B18" -mutfr; done
for T in 4 5; do world MUTFR 26 5 1,2,3,5 $T "$B26" -mutfr; done
rm -rf "$TMP"
