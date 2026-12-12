#!/usr/bin/env bash
# Referee (machine 3, 2026-11-27): for every --lean2 row (i, W) of a committed certificate whose strip has at most SMAX
# states, recompute that one span with the exact tm_build/eval_cert path of bridges_per.c (no --lean, no --lean2) at
# the certificate's x and compare the CERT lines with the committed (lean2) ones.  1 thread, nice 19, ulimit -v 600000.
# Usage: lean2_rows_vs_exact.sh BPER OUTDIR SMAX TAG...
set -u
B=$1; O=$2; SMAX=$3; shift 3; R=problems/saw/results/arch_m3
mkdir -p $O
for T in "$@"; do
  for f in $R/${T}_start*.txt; do
    base=$(head -1 $f | sed 's/.*cores): //' | cut -d' ' -f2-6)
    X=$(grep -m1 '^XC' $f | awk '{print $2}')
    grep -h '^# lean2 i=' $f | while read -r _ _ ii WW _ ss _; do
      i=${ii#i=}; W=${WW#W=}; s=${ss#states=}
      [ "$s" -le "$SMAX" ] || continue
      out=$O/${T}_i${i}_W${W}_exact.txt
      ( ulimit -v 600000; OMP_NUM_THREADS=1 nice -n 19 $B $base --threads 1 --starts $i --topskip $i --certfrom $W --cert $((W+1)) $X > $out 2>&1 )
      rc=$?
      a=$(grep -E "^CERT $i $W " $f | sort); b=$(grep -E "^CERT $i $W " $out | sort)
      if [ -n "$a" ] && [ "$a" = "$b" ]; then r=IDENT; else r=DIFF; fi
      echo "$T i=$i W=$W states=$s lines=$(echo "$a" | grep -c CERT) rc=$rc $r" | tee -a $O/summary.txt
    done
  done
done
