#!/bin/sh
# reverify16.sh LCV : referee 286-R. Re-checks out16 files written before the referee fixes (header without lcv=yes):
# the OK/NO lines must be the NO sets of a checked out15/<M>.txt by content, all with M=<M>, header counts and rc=0
# must match, and every OK set must be confirmed by the independent verifier lcv with the same value. A file that
# passes gets "refereed=286R ... lcv=yes reverified=286R" in its header; a file that fails moves to out16/<M>.bad, and an
# out2 verdict built on it (src=out16-NO) moves to out2/<M>.bad so stage 2 redoes that M from out15.
# (out16/hard_sets.txt is simply redone by run_stage16.sh.)
LCV=$1; [ -x "$LCV" ] || { echo "reverify16: no verifier"; exit 1; }
mkdir -p tmp
norm() { python3 -I -c 'import sys
for l in sys.stdin:
    print(" ".join(map(str, sorted(int(x) for x in l.split()))))'; }
pick() { sed 's/.*M=\([0-9]*\) val=\([0-9]*\) .*set: \(.*\)/\1 \2 \3/'; }
for f in out16/[0-9]*.txt; do
  [ -f "$f" ] || continue
  head -1 "$f" | grep -q "lcv=yes" && continue
  M=$(basename "$f" .txt); t=tmp/rv16_$M; ok=no
  h=$(head -1 "$f")
  if head -1 out15/$M.txt 2>/dev/null | grep -q "leafmatch=yes\|reverified=284R" && echo "$h" | grep -q " rc=0 "; then
    grep "^NO" out15/$M.txt | sed 's/.*set: //' | norm | sort > $t.a
    grep "^OK\|^NO" "$f" | sed 's/.*set: //' | norm | sort > $t.b
    n=$(grep -c "^OK\|^NO" "$f"); k=$(grep -c "^OK" "$f"); bm=$(grep "^OK\|^NO" "$f" | grep -v -c " M=$M ")
    other=$(sed 1d "$f" | grep -v -c "^OK\|^NO")
    hs=$(echo "$h" | sed -n 's/.* sets=\([0-9]*\) .*/\1/p'); hk=$(echo "$h" | sed -n 's/.* ok=\([0-9]*\) .*/\1/p')
    grep "^OK" "$f" | sed 's/.*set: //' > $t.ok
    "$LCV" check 12 16000000 < $t.ok > $t.lcv 2>/dev/null; lrc=$?
    if cmp -s $t.a $t.b && [ "$bm" -eq 0 ] && [ "$other" -eq 0 ] && [ "$hs" = "$n" ] && [ "$hk" = "$k" ] && [ "$lrc" -eq 0 ] \
       && [ "$(grep "^OK" "$f" | pick)" = "$(grep "^OK" $t.lcv | pick)" ] && [ "$(grep -c . $t.lcv)" -eq "$k" ]; then ok=yes; fi
  fi
  if [ $ok = yes ]; then
    { echo "$h" | sed 's/PROVISIONAL(Lemma C unrefereed)/refereed=286R/' | sed 's/$/ content=yes badM=0 lcv=yes reverified=286R/'; sed 1d "$f"; } > "$f.part" && mv "$f.part" "$f"
    echo "reverify16: $M ok"
  else
    mv "$f" out16/$M.bad; echo "reverify16: $M FAILED, moved to out16/$M.bad"
    [ -f out2/$M.txt ] && head -1 out2/$M.txt | grep -q "src=out16-NO" && mv out2/$M.txt out2/$M.bad && echo "  and out2/$M.txt -> out2/$M.bad"
  fi
  rm -f $t.a $t.b $t.ok $t.lcv
done
