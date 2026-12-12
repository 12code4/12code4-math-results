#!/usr/bin/env bash
# Merge the per-start-class outputs of one x, build the self-contained certificate file and run the three exact
# checkers plus the Newton step (Claude, machine 3, 2026-11-26).  Run from the worktree root.
# Usage: finish.sh OUTDIR LATNAME WMAX TAG [EPS]
set -u
O=$1; LAT=$2; W=$3; TAG=$4; EPS=${5:-1e-9}
S=problems/saw-connective/src
B=$O/${LAT}_W${W}_${TAG}
ulimit -v ${FINISH_VMEM:-2000000}
# Start classes from which no bridge starts (structurally zero rows; bridges_per_post.py --zero-starts), per lattice
# and height as used on machine 3 (referee fix F2, 2026-11-27): 4.6.12 with h = (1 1 1 -1) has none from classes 0, 1.
case "$LAT" in
  4-6-12) ZS="--zero-starts 0,1" ;;
  *) ZS="" ;;
esac
python3 $S/round2_claude/merge_certs.py ${B}_merged.txt ${B}_start*.txt
nice -n 19 python3 $S/bridges_per_post.py post ${B}_merged.txt --cert-out ${B}_cert.txt $ZS > ${B}_check_post.txt; echo "post rc=$?" >> ${B}_check_post.txt
nice -n 19 python3 $S/round2_claude/cert_centered.py ${B}_cert.txt > ${B}_check_centered.txt 2>&1; echo "centered rc=$?" >> ${B}_check_centered.txt
nice -n 19 python3 $S/referee_arch_lower_fable/cert_fable.py ${B}_cert.txt > ${B}_check_fable.txt 2>&1; echo "fable rc=$?" >> ${B}_check_fable.txt
python3 $S/arch_m3/newton.py --eps $EPS ${B}_start*.txt > ${B}_newton.txt
rm -f ${B}_merged.txt
tail -n 3 ${B}_check_post.txt; grep -iE "reserve|HOLDS|FAIL|min ratio|rho" ${B}_check_centered.txt | head -8; grep -iE "HOLDS|FAIL|robust" ${B}_check_fable.txt | head -4; cat ${B}_newton.txt
