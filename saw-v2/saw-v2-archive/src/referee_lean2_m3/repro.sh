#!/usr/bin/env bash
# Referee (machine 3, 2026-11-27): re-run every start-class job of the certificates under review with a fresh build of
# bridges_per.c at 937e093, from scratch (no --leanload: the top-span lean tables are rebuilt; no --dbtoo), and compare
# the XC/CERT/LOW lines with the committed start files.  1 thread, nice 19, ulimit -v 600000.  Run from the worktree root.
# Usage: [SG=glob] repro.sh BPER OUTDIR TAG...   (TAG e.g. 3-3-4-3-4_W18_p2; SG restricts the start-file suffix)
set -u
B=$1; O=$2; shift 2; R=problems/saw/results/arch_m3
mkdir -p "$O"
for T in "$@"; do
  for f in $R/${T}_start${SG:-*}.txt; do
    s=$(basename $f .txt); s=${s##*_start}
    cmd=$(head -1 $f | sed 's/.*cores): //' | sed 's/--leanload [^ ]*//; s/--dbtoo//' | cut -d' ' -f2-)
    out=$O/${T}_start$s.txt
    t0=$(date +%s)
    ( ulimit -v 600000; OMP_NUM_THREADS=1 nice -n 19 $B $cmd > $out 2>&1; echo "## rc=$? wall=$(( $(date +%s) - t0 ))s" >> $out )
    a=$(grep -E '^(XC|CERT|LOW) ' $f | sort | sha256sum | cut -c1-16); b=$(grep -E '^(XC|CERT|LOW) ' $out | sort | sha256sum | cut -c1-16)
    n=$(grep -cE '^(XC|CERT|LOW) ' $out)
    if [ "$a" = "$b" ]; then r=IDENT; else r=DIFF; fi
    echo "$T start$s lines=$n committed=$a rerun=$b $r $(tail -1 $out)" | tee -a $O/repro_summary.txt
  done
done
