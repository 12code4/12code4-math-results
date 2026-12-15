#!/bin/sh
# reverify15.sh : run once on out15 files made before the referee fixes (commit with Entry 284-R).
# Re-checks every out15/<M>.txt with the fixed verifier (--n 9, --leaves out/<M>.txt, leaf match by content).
# A passing file gets its header rewritten (PROVISIONAL dropped, "reverified=284R" added); a failing one moves to
# out15/<M>.bad, so run_stage15.sh redoes it.
HERE=$(cd "$(dirname "$0")" && pwd); cd "$HERE"
REPO=$(git rev-parse --show-toplevel); VER=$REPO/problems/erdos-708/src/g9g11/verify_pairpack_claude.py
mkdir -p tmp; good=0; bad=0
for f in out15/[0-9]*.txt; do
  [ -f "$f" ] || continue; M=$(basename "$f" .txt)
  head -1 "$f" | grep -q "reverified=284R\|leafmatch=yes" && continue
  if [ ! -f out/$M.txt ]; then echo "no out/$M.txt: cannot match leaves"; mv "$f" out15/$M.bad; bad=$((bad+1)); continue; fi
  grep "^L " out/$M.txt > tmp/rv_$M.in
  n=$(grep -c . tmp/rv_$M.in); ok=$(grep -c "^OK" "$f"); no=$(grep -c "^NO" "$f")
  python3 "$VER" 12 --n 9 --leaves tmp/rv_$M.in < "$f" > /dev/null; v=$?
  u=$(grep -c . tmp/rv_$M.in.uncert)
  if [ $v -eq 0 ] && [ "$u" -eq "$no" ] && [ $((ok+no)) -eq "$n" ]; then
    { head -1 "$f" | sed 's/ PROVISIONAL(Lemma P unrefereed)//; s/$/ reverified=284R/'; tail -n +2 "$f"; } > "$f.tmp" && mv "$f.tmp" "$f"; good=$((good+1))
  else mv "$f" out15/$M.bad; bad=$((bad+1)); fi
  rm -f tmp/rv_$M.in tmp/rv_$M.in.uncert
done
echo "reverify15: passed $good, moved to .bad $bad"
