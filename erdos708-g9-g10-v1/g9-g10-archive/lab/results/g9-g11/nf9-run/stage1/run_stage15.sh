#!/bin/sh
# run_stage15.sh [JOBS]  -- stage 1.5 (Entry 284): Lemma P certificates for stage-1 leftovers.
# For every clean out/<M>.txt with leaves>0 and no out15/<M>.txt yet, runs s15_one.sh. Then run_stage2.sh checks
# only the sets pairpack could not certify (it reads out15/<M>.txt when present).
# Lemma P passed its referee (Entry 284-R). Files made before that: run ./reverify15.sh once first. If ever in doubt,
# run stage 2 on every set with  S2_ALL=1 ./run_stage2.sh  (ignores out15).
set -u
J=${1:-4}
HERE=$(cd "$(dirname "$0")" && pwd); cd "$HERE"
REPO=$(git rev-parse --show-toplevel)
PP=${PP:-$HERE/pairpack}
SRC=$REPO/problems/erdos-708/src/g9g11/pairpack_cert_claude.c
{ [ -x "$PP" ] && [ "$PP" -nt "$SRC" ]; } || cc -O2 -o "$PP" "$SRC" -lm || exit 1
mkdir -p out15 tmp
./reverify15.sh
for f in out/*.txt; do
  [ -f "$f" ] || continue
  M=$(basename "$f" .txt)
  head -1 "$f" | grep -q "leaves=0 " && continue
  [ -f out15/$M.txt ] && continue
  echo $M
done | sort -n > tmp/todo_s15.txt
echo "stage 1.5: $(wc -l < tmp/todo_s15.txt) M, $J jobs"
xargs -r -P "$J" -n 1 ./s15_one.sh "$PP" < tmp/todo_s15.txt
git add out15 && git commit -qm "g(9) stage 1.5 (Lemma P) certificates" && git push -q origin HEAD
ls out15/*.bad 2>/dev/null | head
echo "stage 1.5 finished"
