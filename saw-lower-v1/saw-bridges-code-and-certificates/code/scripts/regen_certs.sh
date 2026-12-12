#!/usr/bin/env bash
# Referee fixes F2/F3 (notes/review-lean2-arch-m3-2026-11-claude.md, 2026-11-27, Claude, machine 3).
# For each certificate made by finish.sh: merge the start files again with the fixed merge_certs.py, re-run today's
# bridges_per_post.py post (with --zero-starts 0,1 on 4.6.12) and write the new _cert.txt to a temporary file;
# replace the committed _cert.txt only if its XC, CERT, LOW and V lines are identical (diff), i.e. only the header changed.
# For the 4.6.12 W = 20, 25 files (single in-process runs, header already present) only post is re-run.
# Output: results/arch_m3/<base>_check_post_r.txt (today's post) and a summary on stdout.  Run from the worktree root.
set -u
ulimit -v 2000000
S=problems/saw-connective/src; O=problems/saw-connective/results/arch_m3; T=${TMPDIR:-/tmp}/regen_certs; mkdir -p $T
core() { grep -E '^(XC|CERT|LOW|V) ' "$1"; }
for B in 3-3-3-3-6_W16_p1 3-3-3-3-6_W16_p2 3-3-4-3-4_W18_p1 3-3-4-3-4_W18_p2 3-3-4-3-4_W19_p2 \
         3-4-6-4_W24_p1 3-4-6-4_W24_p2 3-4-6-4_W24_p3 4-6-12_W30_p1 4-6-12_W30_p2 4-6-12_W30_p3; do
  ZS=""; case $B in 4-6-12*) ZS="--zero-starts 0,1";; esac
  python3 $S/round2_claude/merge_certs.py $T/${B}_merged.txt $O/${B}_start*.txt > /dev/null || { echo "$B: merge FAILED"; continue; }
  nice -n 19 python3 $S/bridges_per_post.py post $T/${B}_merged.txt --cert-out $T/${B}_cert.txt $ZS > $O/${B}_check_post_r.txt; rc=$?
  echo "post rc=$rc ($(date -u +%FT%TZ), today's bridges_per_post.py ${ZS:-without --zero-starts}, merged with the fixed merge_certs.py)" >> $O/${B}_check_post_r.txt
  if cmp -s <(core $O/${B}_cert.txt) <(core $T/${B}_cert.txt); then
    sed "s|$T/|$O/|" $T/${B}_cert.txt > $O/${B}_cert.txt
    echo "$B: post rc=$rc; XC/CERT/LOW/V lines identical ($(core $O/${B}_cert.txt | wc -l)); _cert.txt regenerated with header: $(grep -c '^# bridges_per:' $O/${B}_cert.txt) line"
  else
    echo "$B: post rc=$rc; core lines DIFFER, _cert.txt kept as it was"
  fi
  rm -f $T/${B}_merged.txt $T/${B}_cert.txt
done
for B in 4-6-12_W20_run 4-6-12_W20_e8 4-6-12_W25_run_e8; do
  nice -n 19 python3 $S/bridges_per_post.py post $O/${B}_cert.txt --zero-starts 0,1 > $O/${B}_check_post_r.txt; rc=$?
  echo "post rc=$rc ($(date -u +%FT%TZ), today's bridges_per_post.py --zero-starts 0,1)" >> $O/${B}_check_post_r.txt
  echo "$B: post rc=$rc; $(grep -h '^CERTIFIED\|^NOT' $O/${B}_check_post_r.txt)"
done
