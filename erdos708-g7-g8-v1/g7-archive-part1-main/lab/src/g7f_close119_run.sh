#!/bin/bash
# One production chunk of the close-119 lane (notes/g7-close119-2026-11-claude.md, Section 4).
#   bash src/g7f_close119_run.sh PART SEEDDIR SCHED
# PART = a (M = 119, ids from 5,000,000), b (M = 121, 123, ids from 6,000,000) or c (M = 123, ids
# from 7,000,000; started when part a had finished, to use its free core).
# SEEDDIR holds the gunzipped seed certificates strip_main, front2_prod, cheap_cmpB, cheap_prod0,
# cheap_prod1 (*.cert.txt).  Each part also seeds the other part's file and re-reads its own query
# log (resume: K lines, CAPs and FAILs of earlier chunks are not asked again).  The query log of
# Entry 169's part 0 is read as a memo (its M = 119 CAPs and FAILs).  One core, nice 19, <= 45 min.
set -e
cd "$(dirname "$0")"
P=$1; SD=$2; SCHED=$3
OUT=../results/g7f/close119
mkdir -p $OUT
case $P in
  a) ONLY=119; BASE=5000000 ;;
  b) ONLY=${ONLY_B:-121,123}; BASE=6000000 ;;
  c) ONLY=123; BASE=7000000 ;;
esac
OTHERS=""
for Q in a b c; do [ $Q != $P ] && OTHERS="$OTHERS --seed-cert $OUT/part$Q"; done
exec nice -n 19 python3 g7f_front3.py run 99 124 $OUT/part$P --only $ONLY --PF 23 --sched "$SCHED" \
  --cap 300000 --win g7f_window2 --refl --id-base $BASE \
  --seed-cert $SD/strip_main --seed-cert $SD/front2_prod --seed-cert $SD/cheap_cmpB \
  --seed-cert $SD/cheap_prod0 --seed-cert $SD/cheap_prod1 $OTHERS \
  --qmemo ../results/g7f/cheap/prod0.q.txt.gz --qlog $OUT/part$P.q.txt \
  --deadline 2400 --hard 2650
