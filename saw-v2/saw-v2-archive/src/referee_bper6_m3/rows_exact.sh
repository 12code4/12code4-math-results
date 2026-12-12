#!/usr/bin/env bash
# Referee of the bper6 phase-2 certificates (2026-11-27): recompute the rows W < WTOP of a committed certificate
# with the refereed exact path only (tm_build + eval_cert(full = 1): no --lean, no --lean2, top span skipped) at
# the certificate's own x, and compare the CERT lines bit for bit with the committed start files.  Rows
# W >= LEAN2W of the committed files came from --lean2 (lean tables), rows below from the same exact path.
# Every process: ulimit -v 2500000, nice -n 19, 1 thread, one at a time.
# Usage: rows_exact.sh BPER OUTDIR LATNAME "HA HB SC SD" CERTPREFIX WTOP "CLASSES"
set -u
BP=$1; O=$2; LN=$3; HS=$4; CP=$5; WT=$6; CL=$7
S=problems/saw/src; L=$S/lattices/$LN.lat; RA=problems/saw/results/arch_m3
mkdir -p $O; ulimit -v 2500000; export OMP_NUM_THREADS=1
XC=$(grep -m1 '^XC' $RA/${CP}_cert.txt | awk '{print $2}')
tot=0; same=0
for i in $CL; do
  t0=$(date +%s)
  nice -n 19 $BP $L $HS --threads 1 --starts $i --topskip $i --cert $WT $XC > $O/${CP}_rows_i$i.txt; rc=$?
  grep '^CERT' $O/${CP}_rows_i$i.txt | awk -v w=$WT '$3 < w' | sort > $O/a.$$
  grep '^CERT' $RA/${CP}_start$i.txt | awk -v w=$WT '$3 < w' | sort > $O/b.$$
  n=$(wc -l < $O/b.$$); tot=$((tot + n))
  if cmp -s $O/a.$$ $O/b.$$; then r=IDENT; same=$((same + n)); else r=DIFF; fi
  echo "class $i: rows W < $WT, $n committed CERT lines, $(wc -l < $O/a.$$) recomputed: $r (rc=$rc, $(( $(date +%s) - t0 )) s)"
  rm -f $O/a.$$ $O/b.$$
done
echo "ROWS_EXACT $CP W < $WT: $same of $tot committed CERT lines bit-identical to the exact path"
