#!/usr/bin/env bash
# Referee round 3 (machine 3, 2026-11-27): the three committed checkers and cert_ref.py on the new certificates
# (3^3.4^2 W = 14 round 2, 3.4.6.4 W = 26, 3^4.6 W = 17).  Usage (from the worktree root): run_round2.sh OUTDIR
set -u
O=$1; S=problems/saw/src; R=problems/saw/results/arch_m3
mkdir -p "$O"
ulimit -v 600000
for f in 3-3-3-4-4_W14_p2 3-3-3-3-6_W17_p2 3-4-6-4_W26_p2; do
  lat=$S/lattices/${f%%_W*}.lat
  for c in post centered fable ref; do
    t0=$(date +%s)
    case $c in
      post)     nice -n 19 python3 $S/bridges_per_post.py post $R/${f}_cert.txt > $O/${f}_post.txt 2>&1;;
      centered) nice -n 19 python3 $S/round2_claude/cert_centered.py $R/${f}_cert.txt > $O/${f}_centered.txt 2>&1;;
      fable)    nice -n 19 python3 $S/referee_arch_lower_fable/cert_fable.py $R/${f}_cert.txt > $O/${f}_fable.txt 2>&1;;
      ref)      nice -n 19 python3 $S/referee_lean2_m3/cert_ref.py $R/${f}_cert.txt $lat --reserve --startfiles "$R/${f}_start*.txt" > $O/${f}_ref.txt 2>&1;;
    esac
    echo "$c rc=$? wall=$(( $(date +%s) - t0 ))s" >> $O/${f}_$c.txt
  done
done
echo ALLDONE > $O/done.txt
