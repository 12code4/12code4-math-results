#!/usr/bin/env bash
# Referee 4.6.12 W = 35 (machine 3, 2026-11-28): re-run the lab's three checkers on the committed files.
# Usage (from the worktree root): run_labcheckers.sh TAG   (TAG = p1 or p2)
set -u
T=$1
S=problems/saw/src; A=problems/saw/results/arch_m3
O=problems/saw/results/referee_4612_W35_m3/labcheckers
B=4-6-12_W35_$T
ulimit -v 2000000
export OMP_NUM_THREADS=1
mkdir -p $O
python3 $S/round2_claude/merge_certs.py $O/${B}_merged.txt $A/${B}_start*.txt > $O/${B}_merge.log
( time nice -n 19 python3 $S/bridges_per_post.py post $O/${B}_merged.txt --cert-out $O/${B}_cert_regen.txt --zero-starts 0,1 ) > $O/${B}_check_post.txt 2>&1; echo "post rc=$?" >> $O/${B}_check_post.txt
( time nice -n 19 python3 $S/round2_claude/cert_centered.py $A/${B}_cert.txt ) > $O/${B}_check_centered.txt 2>&1; echo "centered rc=$?" >> $O/${B}_check_centered.txt
( time nice -n 19 python3 $S/referee_arch_lower_fable/cert_fable.py $A/${B}_cert.txt ) > $O/${B}_check_fable.txt 2>&1; echo "fable rc=$?" >> $O/${B}_check_fable.txt
rm -f $O/${B}_merged.txt
