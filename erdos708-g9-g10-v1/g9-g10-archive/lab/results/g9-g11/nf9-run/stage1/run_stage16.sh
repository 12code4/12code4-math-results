#!/bin/sh
# run_stage16.sh [JOBS] -- stage 1.6 (Entry 286): Lemma C (case split on coinciding points) on the sets that Lemma P
# left (NO lines of out15). Run after run_stage15.sh and before run_stage2.sh; stage 2 then checks only the sets with a
# NO line in out16/<M>.txt (src=out16-NO). Lemma C passed its referee with fixes (Entry 286-R): every OK is re-checked
# by the referee's independent verifier lcv (Rust; needs cargo, no crates), and out16 files are matched to out15 by
# content. Stage 2 uses an out16 file only if its header says lcv=yes.
# Memory: about 0.8 GB per job (hash table) plus up to ~1 GB for lcv on the hardest sets.
set -u
J=${1:-4}
HERE=$(cd "$(dirname "$0")" && pwd); cd "$HERE"
REPO=$(git rev-parse --show-toplevel)
CO=${CO:-$HERE/coinc_cert}
SRC=$REPO/problems/erdos-708/src/g9g11/coinc_cert_claude.c
{ [ -x "$CO" ] && [ "$CO" -nt "$SRC" ]; } || cc -O2 -o "$CO" "$SRC" || exit 1
grep -q "fix C1" "$SRC" || { echo "coinc_cert source lacks referee fix C1; refusing"; exit 1; }
LCVDIR=$REPO/problems/erdos-708/src/g9g11/referee-coinc/lcv
LCV=${LCV:-$HERE/lcv}
if ! { [ -x "$LCV" ] && [ "$LCV" -nt "$LCVDIR/src/main.rs" ]; }; then
  command -v cargo >/dev/null 2>&1 || { [ -x "$HOME/.cargo/bin/cargo" ] && PATH=$HOME/.cargo/bin:$PATH; }
  ( cd "$LCVDIR" && cargo build --release -q --offline ) && cp "$LCVDIR/target/release/lcv" "$LCV" || { echo "cannot build lcv (needs cargo); stage 1.6 not run"; exit 1; }
fi
mkdir -p out16 tmp
./reverify16.sh "$LCV"     # referee 286-R: re-check out16 files made before the fixes (lcv=yes or .bad)
for f in out15/[0-9]*.txt; do
  [ -f "$f" ] || continue
  M=$(basename "$f" .txt)
  head -1 "$f" | grep -q " no=0 " && continue
  # done if checked by lcv and either made with the named-types rule of Entry 289 (and the orders of 288) or nothing was left (no=0)
  [ -f out16/$M.txt ] && head -1 out16/$M.txt | grep -q "lcv=yes" && head -1 out16/$M.txt | grep -q "named=289\| no=0 " && continue
  echo $M
done | sort -n > tmp/todo_s16.txt
echo "stage 1.6: $(wc -l < tmp/todo_s16.txt) M, $J jobs"
xargs -r -P "$J" -n 1 ./s16_one.sh "$CO" "$LCV" < tmp/todo_s16.txt
# HARD lists (stage 2 timeouts): lines "M a1..a9" or "HARD M set: a1..a9" (fix C5: both formats). Certify what Lemma C
# can (each OK re-checked by lcv); the rest goes to out16/hard_left.txt, and only those still need hbox9k uncapped.
if [ -s hard_sets.txt ]; then   # always redone (a few sets; the list can grow)
  sed -E 's/^HARD ([0-9]+) set: /\1 /' hard_sets.txt | grep . | sed 's/^/L /' > tmp/s16_hard.in
  "$CO" 12 16000000 9 < tmp/s16_hard.in > tmp/s16_hard.out; rc=$?
  n=$(grep -c . tmp/s16_hard.in); ok=$(grep -c "^OK" tmp/s16_hard.out); no=$(grep -c "^NO" tmp/s16_hard.out)
  grep "^OK" tmp/s16_hard.out | sed 's/.*set: //' > tmp/s16_hard.ok
  "$LCV" check 12 16000000 < tmp/s16_hard.ok > tmp/s16_hard.lcv; lrc=$?
  a=$(grep "^OK" tmp/s16_hard.out | sed 's/.*M=\([0-9]*\) val=\([0-9]*\) .*set: \(.*\)/\1 \2 \3/')
  b=$(grep "^OK" tmp/s16_hard.lcv | sed 's/.*M=\([0-9]*\) val=\([0-9]*\) .*set: \(.*\)/\1 \2 \3/')
  if [ "$rc" -eq 0 ] && [ "$lrc" -eq 0 ] && [ $((ok+no)) -eq "$n" ] && [ "$a" = "$b" ]; then
    { echo "C hard refereed=286R sets=$n ok=$ok no=$no rc=$rc lcv=yes"; cat tmp/s16_hard.out; } > out16/hard_sets.txt
    grep "^NO" tmp/s16_hard.out | sed 's/.*M=\([0-9]*\) .*set: /\1 /' > out16/hard_left.txt
  else echo "hard list: Lemma C run or lcv check failed (rc=$rc lrc=$lrc), left unchanged"; fi
fi
[ "${S16_NOCOMMIT:-0}" = 1 ] || { git add out16 && git commit -qm "g(9) stage 1.6 (Lemma C) certificates, lcv-checked" && git push -q origin HEAD; }
ls out16/*.bad 2>/dev/null | head
echo "stage 1.6 finished"
