#!/usr/bin/env bash
# Referee (machine 3, 2026-11-27): run the three committed exact checkers on the certificate files under review.
# Usage (from the worktree root): run_checkers.sh OUTDIR
set -u
O=$1; S=problems/saw/src; R=problems/saw/results/arch_m3
mkdir -p "$O"
ulimit -v 600000
for f in 3-3-4-3-4_W18_p2 3-3-3-3-6_W16_p2 3-4-6-4_W24_p3 4-6-12_W30_p3 4-6-12_W30_p2; do
  zs=""; case $f in 4-6-12*) zs="--zero-starts 0,1";; esac
  for c in post centered fable; do
    t0=$(date +%s)
    case $c in
      post)     nice -n 19 python3 $S/bridges_per_post.py post $R/${f}_cert.txt $zs > $O/${f}_post.txt 2>&1;;
      centered) nice -n 19 python3 $S/round2_claude/cert_centered.py $R/${f}_cert.txt > $O/${f}_centered.txt 2>&1;;
      fable)    nice -n 19 python3 $S/referee_arch_lower_fable/cert_fable.py $R/${f}_cert.txt > $O/${f}_fable.txt 2>&1;;
    esac
    echo "$c rc=$? wall=$(( $(date +%s) - t0 ))s" >> $O/${f}_$c.txt
  done
done
echo ALLDONE > $O/checkers_done.txt
