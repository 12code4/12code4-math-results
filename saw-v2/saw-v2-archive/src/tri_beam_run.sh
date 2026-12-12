#!/usr/bin/env bash
# Driver for the triangular beam port (notes/tri-beam-2026-11-claude.md).  Cloud container; every run
# is pinned to one core (PIN, default taskset -c 3), also the 2- and 3-thread runs; outputs in
# results/tri_beam/.  Checked by src/tri_beam_check.py.
# Build first:  gcc -O2 -fopenmp -frounding-math -o $BT problems/saw/src/bridges_tri.c -lm
#   and the pre-port source (git show dccfd29:problems/saw/src/bridges_tri.c) as $BTO.
# The committed Actions log used 2 threads; the exact passes' completion sums are per-thread partial
# sums, so their last ulp depends on the thread count: compare with the log at 2 threads.
# Usage: BT=path/to/btri [BTO=path/to/btri_orig] bash problems/saw/src/tri_beam_run.sh STAGE
#   exact    : --bounds 10, --run 11, --run 12 (beam off; compared with the committed Actions log)
#   exact13  : spans 2..12 at the L = 13 x_c (--cert 12) and the exact lower pass of span 13 (--low 13)
#   beamval  : --bcert L x_L for L = 3..12 at several K, K = 0 passes with the exact row count, threads
#   calib13  : beam passes of span 13 at the certified L = 13 x_c (223 rows), several K
set -euo pipefail
D=problems/saw
O=$D/results/tri_beam
BT=${BT:?set BT to the btri binary}
PIN=${PIN:-taskset -c 3}
mkdir -p $O
X13=0x1.f0d799be024p-3
case "${1:?stage}" in
  exact)
    $PIN $BT --threads 1 --bounds 10 > $O/exact_bounds10_t1.txt
    $PIN ${BTO:?set BTO to the pre-port binary} --threads 1 --bounds 10 > $O/orig_bounds10_t1.txt
    $PIN $BT --threads 2 --bounds 10 > $O/exact_bounds10.txt
    $PIN $BT --threads 2 --run 11 --pred 4.11533 --eps 1e-8 > $O/exact_run11.txt
    $PIN $BT --threads 2 --run 12 --pred 4.11899 --eps 1e-8 > $O/exact_run12.txt
    ;;
  exact13)
    $PIN $BT --threads 2 --cert 12 $X13 > $O/exact13_cert12.txt
    $PIN $BT --threads 2 --low 13 $X13 > $O/exact13_low13.txt
    ;;
  beamval)
    # x_L: certified x_c of the committed log (L <= 10: the --bounds run; 11, 12: the --run lines)
    declare -A XL=([3]=0x1.01461cb816429p-2 [4]=0x1.fc4d02c18778bp-3 [5]=0x1.f8bcf4ef8146ap-3 [6]=0x1.f675042a4d521p-3
                   [7]=0x1.f4e1fb79d99ffp-3 [8]=0x1.f3bcacbaf0931p-3 [9]=0x1.f2de9fc92819p-3 [10]=0x1.f2314b1c76ff6p-3
                   [11]=0x1.f1a6a4e37a75ap-3 [12]=0x1.f1357e5f99bb3p-3)
    # mid-row states (STRUCT mid=) for the K fractions 0.7, 0.5, 0.3, 0.15, 0.05; plus K = 1000, 10, 1
    # (L = 12: K = 0, 0.7, 0.5 left out for time; the K = 0 pass with the exact row count for L <= 11)
    declare -A MID=([3]=74 [4]=276 [5]=1000 [6]=3600 [7]=12979 [8]=46986 [9]=170923 [10]=624804 [11]=2294524 [12]=8462628)
    for L in ${LS:-3 4 5 6 7 8 9 10 11 12}; do
      m=${MID[$L]}
      if [ $L -le 11 ]; then ks="0"; fs="70 50 30 15 5"; else ks=""; fs="30 15 5"; fi
      for f in $fs; do k=$((m * f / 100)); [ $k -ge 1 ] && ks="${ks:+$ks,}$k"; done
      ks="$ks,1000,10,1"
      $PIN $BT --threads 1 --bcert $L ${XL[$L]} --keep $ks > $O/bcert_L$L.txt
      if [ $L -le 11 ]; then
        rows=$(awk -v L=$L '$1=="CERT" && $2==L && $3==L {print $8}' $O/bcert_L$L.txt)
        $PIN $BT --threads 1 --brows $rows --bpass $L ${XL[$L]} --keep 0 > $O/bpass0_L$L.txt   # K = 0, exact row count
      fi
    done
    # thread independence (short runs): L = 10 and 11, K = 0.3 mid, 1/2/3 threads
    [ -n "${LS:-}" ] && exit 0
    for L in 10 11; do
      k=$((${MID[$L]} * 30 / 100))
      for t in 1 2 3; do $PIN $BT --threads $t --bpass $L ${XL[$L]} --keep 0,$k > $O/threads_L${L}_t$t.txt; done
    done
    ;;
  calib13)
    # mid(13) = 31335344; K = 0.4, 0.3, 0.2, 0.1, 0.05 x mid; fixed 223 rows (= the exact LOW 13 line)
    $PIN $BT --threads 1 --brows 223 --bpass 13 $X13 --keep ${2:-12534137,9400603,6267068,3133534,1566767} > $O/calib13${3:-}.txt
    ;;
  *) echo "unknown stage $1"; exit 2 ;;
esac
