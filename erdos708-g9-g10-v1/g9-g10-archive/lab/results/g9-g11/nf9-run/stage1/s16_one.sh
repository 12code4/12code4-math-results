#!/bin/sh
# s16_one.sh COINC LCV M : stage 1.6 (Entry 286, Lemma C; refereed in Entry 286-R). Runs the coinciding-points
# certificate on the sets of out15/<M>.txt that Lemma P could not certify (its NO lines), then (referee fixes C2, C4)
#   - checks that the OK/NO lines are exactly the input sets, by content, and all carry M=<M>;
#   - re-runs every OK set through the referee's independent verifier (lcv, Rust, exact state keys), which must also
#     say OK with the same value.
# Writes out16/<M>.txt: "C M refereed=286R sets=<n> ok=<k> no=<r> err=<e> rc=<rc> content=yes lcv=yes secs=<s>" then
# one line per set. Only sets with a NO line here still need the exact checker (stage 2). Anything that fails a check
# goes to out16/<M>.bad, and stage 2 then falls back to out15.
CO=$1; LCV=$2; M=$3; [ -n "$M" ] || exit 1; s=$(date +%s)
head -1 out15/$M.txt 2>/dev/null | grep -q "leafmatch=yes\|reverified=284R" || exit 0     # needs a checked out15 file
grep "^NO" out15/$M.txt | sed 's/.*set: //' > tmp/s16_$M.in
n=$(grep -c . tmp/s16_$M.in)
"$CO" 12 16000000 9 < tmp/s16_$M.in > tmp/s16_$M.out 2>/dev/null; rc=$?
ok=$(grep -c "^OK" tmp/s16_$M.out); no=$(grep -c "^NO" tmp/s16_$M.out); er=$(grep -c "^ERR" tmp/s16_$M.out)
# C2: content check (sets as sorted, single-spaced number lists) and M check
norm() { python3 -I -c 'import sys
for l in sys.stdin:
    print(" ".join(map(str, sorted(int(x) for x in l.split()))))'; }
sed 's/^ *//' tmp/s16_$M.in | norm | sort > tmp/s16_$M.inN
grep "^OK\|^NO" tmp/s16_$M.out | sed 's/.*set: //' | norm | sort > tmp/s16_$M.outN
content=no; cmp -s tmp/s16_$M.inN tmp/s16_$M.outN && content=yes
badm=$(grep "^OK\|^NO" tmp/s16_$M.out | grep -v -c " M=$M ")
# C4: independent re-check of every OK set
lcvok=no
if [ -x "$LCV" ]; then
  grep "^OK" tmp/s16_$M.out | sed 's/.*set: //' > tmp/s16_$M.ok
  "$LCV" check 12 16000000 < tmp/s16_$M.ok > tmp/s16_$M.lcv 2>/dev/null; lrc=$?
  a=$(grep "^OK" tmp/s16_$M.out | sed 's/.*M=\([0-9]*\) val=\([0-9]*\) .*set: \(.*\)/\1 \2 \3/')
  b=$(grep "^OK" tmp/s16_$M.lcv | sed 's/.*M=\([0-9]*\) val=\([0-9]*\) .*set: \(.*\)/\1 \2 \3/')
  [ "$lrc" -eq 0 ] && [ "$a" = "$b" ] && [ "$(grep -c . tmp/s16_$M.lcv)" -eq "$ok" ] && lcvok=yes
fi
{ echo "C $M refereed=286R orders=288 named=289 sets=$n ok=$ok no=$no err=$er rc=$rc content=$content badM=$badm lcv=$lcvok secs=$(( $(date +%s) - s ))"; cat tmp/s16_$M.out; } > out16/$M.txt.part
if [ "$rc" -eq 0 ] && [ "$er" -eq 0 ] && [ $((ok+no)) -eq "$n" ] && [ "$content" = yes ] && [ "$badm" -eq 0 ] && [ "$lcvok" = yes ]; then
  mv out16/$M.txt.part out16/$M.txt; rm -f out16/$M.bad
else mv out16/$M.txt.part out16/$M.bad; fi
rm -f tmp/s16_$M.in tmp/s16_$M.out tmp/s16_$M.inN tmp/s16_$M.outN tmp/s16_$M.ok tmp/s16_$M.lcv
