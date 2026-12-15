#!/bin/sh
# run_chunk.sh CHUNK [JOBS]   -- stage 1 of the g(9) M 539..9449 run (Entry 283).
# Runs every M of chunk CHUNK in manifest.txt with the FIXED NF9 search (commit f4ae4cf8 or later),
# -nf9 -gmax 9, JOBS processes in parallel (default 4). One result file per M: out/<M>.txt =
#   "R <M> rc=<rc> secs=<s> leaves=<n> bin=<md5>"  followed by the leftover sets ("L M a1 ... a9").
# Only a clean run (rc=0) writes out/<M>.txt; a crash or timeout writes out/<M>.bad and is rerun next time.
# rc must be 0; leaves>0 sets go to stage 2 (exact checker). Skips M already in out/ here or on the
# PC branch claude/erdos708-pc-g2 (any file named <M>.txt under results/g9-g11/nf9-run/pc/).
# Commits and pushes out/ after the chunk (and every 20 M) to the current branch.
set -u
C=$1; J=${2:-4}
HERE=$(cd "$(dirname "$0")" && pwd); cd "$HERE"
REPO=$(git rev-parse --show-toplevel); SRC=$REPO/problems/erdos-708/src/g9g11/g9mid_nf9_search_claude.c
grep -q "Entry 283" "$SRC" && grep -q "64-bit: no wrap" "$SRC" || { echo "source lacks the 2026-12-14 fixes (f4ae4cf8 + 2ee0486); update the branch"; exit 1; }
BIN=${BIN:-$HERE/g9nf9}
{ [ -x "$BIN" ] && [ "$BIN" -nt "$SRC" ]; } || cc -O2 -march=native -o "$BIN" "$SRC" || exit 1
MD5=$( (md5sum "$BIN" 2>/dev/null || md5 -q "$BIN") | cut -c1-12)
mkdir -p out tmp
line=$(grep "^$C " manifest.txt) || { echo "no chunk $C"; exit 1; }
git fetch -q origin claude/erdos708-pc-g2 2>/dev/null && git ls-tree -r --full-tree --name-only FETCH_HEAD | grep "results/g9-g11/nf9-run/pc/" | sed 's#.*/##; s#\.txt$##' > tmp/pcdone.txt || : > tmp/pcdone.txt
for M in $(echo "$line" | cut -d' ' -f4-); do
  [ -f out/$M.txt ] && continue
  grep -qx "$M" tmp/pcdone.txt && continue
  echo $M
done > tmp/todo_$C.txt
echo "chunk $C: $(wc -l < tmp/todo_$C.txt) M to run, $J jobs"
xargs -r -P "$J" -n 1 ./one_m.sh "$BIN" "$MD5" < tmp/todo_$C.txt
git add out && git commit -qm "g(9) stage 1 chunk $C done" && git push -q origin HEAD
ls out/*.bad 2>/dev/null | head
echo "chunk $C finished"
