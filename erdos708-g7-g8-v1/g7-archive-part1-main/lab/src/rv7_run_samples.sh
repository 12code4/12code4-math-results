#!/bin/bash
# Referee spot checks of the big g(7) runs (notes/review-g7-2026-11-claude.md §5).
# Run from problems/erdos-708/src after building g7f_enum, g7f_window, rv7_brute.
#   bash rv7_run_samples.sh census        stage-1 census for M = 8..61 (current code, --keepS)
#   bash rv7_run_samples.sh sample M N    residue R(M), a fixed-seed sample of N sets, and
#                                         g7f_window 9 (pipeline stage 2) on it
#   bash rv7_run_samples.sh dec M         rv7_brute dec 9 (independent decision) on that sample
#   bash rv7_run_samples.sh max M K       rv7_brute max (exact max_I h) on the first K sets of it
#   bash rv7_run_samples.sh fulldec M...  rv7_brute dec 9 on all of R(M) for each M (results/review-g7/full_dec.txt)
set -e
OUT=../results/review-g7
case "$1" in
census)
  ./g7f_enum 8 61 --keepS | grep -v '^R ' > $OUT/census_8_61.txt ;;
sample)
  M=$2; N=$3
  ./g7f_enum $M $M --keepS | grep '^R ' > $OUT/R$M.tmp
  python3 -c "
import random, sys
L = open('$OUT/R$M.tmp').read().splitlines()
random.seed(708)
S = random.sample(L, min($N, len(L)))
open('$OUT/sample_R$M.txt', 'w').write('\n'.join(S) + '\n')
print('R($M) size', len(L), 'sample', len(S))"
  rm -f $OUT/R$M.tmp
  ./g7f_window 9 < $OUT/sample_R$M.txt > $OUT/sample_R$M.win.txt 2> $OUT/sample_R$M.win.err
  cat $OUT/sample_R$M.win.err ;;
dec)
  M=$2
  ./rv7_brute dec 9 < $OUT/sample_R$M.txt > $OUT/sample_R$M.dec.txt
  awk '{c[$8]++} END {for (k in c) print k, c[k]}' $OUT/sample_R$M.dec.txt ;;
max)
  M=$2; K=$3
  head -n $K $OUT/sample_R$M.txt | ./rv7_brute max > $OUT/sample_R$M.max.txt
  awk '{c[$9]++} END {for (k in c) print "maxh", k, c[k]}' $OUT/sample_R$M.max.txt ;;
fulldec)
  # full independent decision (rv7_brute dec 9) on all of R(M), for each M given
  shift
  for M in "$@"; do
    s=$(date +%s)
    r=$( { ./g7f_enum $M $M --keepS | grep '^R ' || true; } | ./rv7_brute dec 9 | awk '{c[$8]++; n++} END {printf "sets %d OK %d FAIL %d", n, c["OK"], c["FAIL"]}')
    e=$(date +%s)
    echo "M $M $r wall $((e - s))s" >> $OUT/full_dec.txt
  done ;;
esac
