#!/bin/sh
# s15_one.sh PAIRPACK M : stage 1.5 (Entry 284; Lemma P refereed PASS, Entry 284-R). Runs the Lemma P certificate
# search on every leftover set of out/<M>.txt and re-checks each certificate with verify_pairpack_claude.py.
# Writes out15/<M>.txt: "P M sets=<n> ok=<k> no=<r> verified=<yes|NO> leafmatch=<yes|NO> rc=<rc> secs=<s>" then the
# pairpack lines (OK lines carry the certificate). Only sets with a NO line still need the exact checker (stage 2).
# Referee hardening (284-R): pairpack gets the whole "L M ..." lines, so a line whose max is not M becomes ERR (never
# certified); the verifier gets --leaves, so every certified set is matched to a leaf by content, and the leaves left
# uncertified must be exactly the NO sets.
PP=$1; M=$2; [ -n "$M" ] || exit 1; s=$(date +%s)
REPO=$(git rev-parse --show-toplevel); VER=$REPO/problems/erdos-708/src/g9g11/verify_pairpack_claude.py
grep "^L " out/$M.txt > tmp/s15_$M.in
n=$(grep -c . tmp/s15_$M.in)
"$PP" 2000000 1 < tmp/s15_$M.in > tmp/s15_$M.out 2>/dev/null; rc=$?
ok=$(grep -c "^OK" tmp/s15_$M.out); no=$(grep -c "^NO" tmp/s15_$M.out)
if python3 "$VER" 12 --n 9 --leaves tmp/s15_$M.in < tmp/s15_$M.out > /dev/null; then v=yes; else v=NO; fi
a=$(grep "^NO" tmp/s15_$M.out | sed 's/.*set: //' | python3 -c 'import sys;print(sorted(tuple(sorted(map(int,l.split()))) for l in sys.stdin if l.strip()))')
b=$(cut -d' ' -f3- tmp/s15_$M.in.uncert 2>/dev/null | python3 -c 'import sys;print(sorted(tuple(sorted(map(int,l.split()))) for l in sys.stdin if l.strip()))')
if [ "$a" = "$b" ]; then lm=yes; else lm=NO; fi
{ echo "P $M sets=$n ok=$ok no=$no verified=$v leafmatch=$lm rc=$rc secs=$(( $(date +%s) - s ))"; cat tmp/s15_$M.out; } > out15/$M.txt.part
if [ "$rc" -eq 0 ] && [ "$v" = yes ] && [ "$lm" = yes ] && [ $((ok+no)) -eq "$n" ]; then mv out15/$M.txt.part out15/$M.txt; rm -f out15/$M.bad; else mv out15/$M.txt.part out15/$M.bad; fi
rm -f tmp/s15_$M.in tmp/s15_$M.in.uncert tmp/s15_$M.out
