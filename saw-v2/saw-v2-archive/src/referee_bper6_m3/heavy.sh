#!/usr/bin/env bash
# Referee of the bper6 phase-2 certificates (2026-11-27): the heavier recomputations, one process at a time,
# each under ulimit -v 2500000, nice -n 19, 1 thread (no W >= 24 build):
#   (A) 3^4.6 W = 17 round 2: rows W = 16 (lean2 in the certificate) by the exact path at x_c;
#   (B) fresh reproductions (no --leanload: the top-span tables are rebuilt by lean_build) of whole start-class
#       runs at the certificates' x_c, compared line for line (XC/CERT/LOW) with the committed start files:
#       3^4.6 W = 17 class 0 (top 53.6M states) and 3^3.4^2 W = 14 class 1 (top 97.4M states; committed by bper5
#       from a pre-F4 table, here rebuilt by bper6).
# Usage: heavy.sh BUILDDIR OUTDIR    (run from the repository root)
set -u
B=$1; O=$2; S=problems/saw/src; RA=problems/saw/results/arch_m3; R=$S/referee_bper6_m3
mkdir -p $O; ulimit -v 2500000; export OMP_NUM_THREADS=1
bash $R/rows_exact.sh $B/bper $O/rows 3-3-3-3-6 "1 1 1 -1" 3-3-3-3-6_W17_p2 17 "0 1 2 3 4 5" > $O/rows_exact_3-3-3-3-6_W17_p2_W16.txt 2>&1
repro() {   # LATNAME "HS" CP CLASS LEAN2W WMAX
  local LN=$1 HS=$2 CP=$3 i=$4 L2=$5 WM=$6
  local XC=$(grep -m1 '^XC' $RA/${CP}_cert.txt | awk '{print $2}')
  local t0=$(date +%s)
  nice -n 19 $B/bper $S/lattices/$LN.lat $HS --threads 1 --starts $i --lean --lean2 $L2 --cert $WM $XC > $O/repro_${CP}_i$i.txt 2>&1
  local rc=$?
  grep -E '^(XC|CERT|LOW) ' $O/repro_${CP}_i$i.txt | sort > $O/a.$$
  grep -E '^(XC|CERT|LOW) ' $RA/${CP}_start$i.txt | sort > $O/b.$$
  local r=DIFF; cmp -s $O/a.$$ $O/b.$$ && r=IDENT
  echo "REPRO $CP class $i: $(wc -l < $O/a.$$) XC/CERT/LOW lines recomputed, $(wc -l < $O/b.$$) committed: $r (rc=$rc, $(( $(date +%s) - t0 )) s); $(grep '^# lean i=' $O/repro_${CP}_i$i.txt | grep -o 'closed=[0-9] states=[0-9]*' ) $(grep '^# lean i=' $O/repro_${CP}_i$i.txt | grep -o 'dropped_moves=[0-9]*') $(grep '^# lean i=' $O/repro_${CP}_i$i.txt | grep -o 'rss=[0-9]*MB')"
  rm -f $O/a.$$ $O/b.$$
}
repro 3-3-3-3-6 "1 1 1 -1" 3-3-3-3-6_W17_p2 0 13 17 > $O/repro_summary.txt 2>&1
repro 3-3-3-4-4 "0 1 1 0" 3-3-3-4-4_W14_p2 1 9 14 >> $O/repro_summary.txt 2>&1
echo "## heavy.sh done $(date -u +%FT%TZ)" >> $O/repro_summary.txt
