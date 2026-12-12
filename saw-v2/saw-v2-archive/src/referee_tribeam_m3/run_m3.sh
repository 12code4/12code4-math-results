#!/usr/bin/env bash
# Referee runs for the triangular beam port (machine 3, 2026-11-26).  Every run: ulimit -v 500000,
# 1 thread (the thread test: 3 threads pinned to one core), L <= 10.  Outputs in
# results/referee_tribeam_m3/.  Binaries are built from the committed sources:
#   BT  = bridges_tri.c at 397f456 (beam port)       BTO = bridges_tri.c at ac0e4cb^ (pre-port)
#   TD  = tri_dfs (this directory)
#   BTI = prefix of the injected over-count controls (inject.sh; the .nst copies, self-test die() off)
# Usage: BT=... BTO=... bash run_m3.sh STAGE
set -euo pipefail
D=$(cd "$(dirname "$0")/../.." && pwd)
O=$D/results/referee_tribeam_m3
mkdir -p $O
lim() { ulimit -v 500000; nice -n 19 "$@"; }
# certified x_c of the committed logs (L <= 10: --bounds 10)
declare -A XL=([3]=0x1.01461cb816429p-2 [4]=0x1.fc4d02c18778bp-3 [5]=0x1.f8bcf4ef8146ap-3 [6]=0x1.f675042a4d521p-3
               [7]=0x1.f4e1fb79d99ffp-3 [8]=0x1.f3bcacbaf0931p-3 [9]=0x1.f2de9fc92819p-3 [10]=0x1.f2314b1c76ff6p-3)
declare -A MID=([3]=74 [4]=276 [5]=1000 [6]=3600 [7]=12979 [8]=46986 [9]=170923 [10]=624804)
klist() {  # 16 values: 0, tiny K, and fractions of mid
  local m=$1 ks="0,1,2,3,5,10,30,100"
  for f in 1 3 10 30 50 70 90; do ks="$ks,$((m * f / 100 > 0 ? m * f / 100 : 1))"; done
  echo "$ks,$((m - 1))"
}
case "${1:?stage}" in
  beamoff)   # beam off: pre-port vs port, 1 thread
    for b in BT BTO; do
      bin=${!b}; tag=$([ $b = BT ] && echo new || echo orig)
      lim $bin --threads 1 --series 7 13 > $O/${tag}_series7.txt
      lim $bin --threads 1 --run 10 --pred 4.1108 --eps 1e-8 > $O/${tag}_run10_t1.txt
      lim $bin --threads 1 --cert 9 0x1.9p-3 > $O/${tag}_cert9_x02_t1.txt
    done ;;
  bcert)     # beam <= exact hi at x_L and at x = 0.2, K from 0 to tiny
    for L in ${LS:-3 4 5 6 7 8 9 10}; do
      lim $BT --threads 1 --bcert $L ${XL[$L]} --keep $(klist ${MID[$L]}) > $O/bcert_L${L}_xc.txt
      lim $BT --threads 1 --bcert $L 0x1.999999999999ap-3 --keep $(klist ${MID[$L]}) > $O/bcert_L${L}_x02.txt
    done ;;
  dfs)       # independent counts (TD = tri_dfs binary, gcc -O2 tri_dfs.c): by extent, and length-capped
    for a in "3 8" "6 3" "7 2" "8 2" "10 1" "4 5" "5 4" "7 3" "6 4" "4 6" "5 5"; do lim $TD $a > $O/dfs_$(echo $a | tr ' ' _).txt; done
    for L in 2 3 4 5 6 7 8; do lim $TD $L 15 15 > $O/dfsN_${L}_15.txt; done
    lim $BT --threads 1 --series 8 16 > $O/new_series8_16.txt ;;
  sandwich)  # fixed rows R: beam vs the independent DFS polynomials (tri_dfs.c), x = x_L and 0.2
    for f in $O/dfs_*.txt; do
      b=$(basename $f .txt); L=$(echo $b | cut -d_ -f2); H=$(echo $b | cut -d_ -f3)
      for R in $(seq 1 $H); do
        for X in ${XL[$L]} 0x1.999999999999ap-3; do
          lim $BT --threads 1 --brows $R --bpass $L $X --keep $(klist ${MID[$L]}) | grep -E '^(XB|BEAMPASS)'
        done
      done > $O/sandwich_L${L}_H${H}.txt
    done ;;
  threads)   # 1 vs 3 threads (3 pinned to one core), L = 9, 10
    for L in 9 10; do
      k=$((${MID[$L]} * 30 / 100))
      for t in 1 3; do lim taskset -c 3 $BT --threads $t --bpass $L ${XL[$L]} --keep 0,$k,1000,3 > $O/threads_L${L}_t$t.txt; done
    done ;;
  inject)    # over-count controls: the same comparisons must FAIL on these binaries
    for v in dropzero compexp stale; do
      bin=$BTI.$v.nst
      lim $bin --threads 1 --bcert 6 ${XL[6]} --keep 0,1000,100,10,3,1 > $O/inject_${v}_bcert6.txt || true
      for R in 1 2 3; do lim $bin --threads 1 --brows $R --bpass 6 ${XL[6]} --keep 0,1000,100,10,3,1 | grep -E '^(XB|BEAMPASS)' || true; done > $O/inject_${v}_sandwich_L6_H3.txt
    done
    lim $BTI.merge.nst --threads 1 --bcert 8 ${XL[8]} --keep 0,30000,10000,1000,100 > $O/inject_merge_bcert8.txt || true ;;
  check)     # all comparisons (exit 1 on any failure)
    P="python3 $(dirname "$0")/cmp_m3.py"
    for t in series7 run10_t1 cert9_x02_t1 bounds10_t1; do $P beamoff $O/orig_$t.txt $O/new_$t.txt; done
    $P series $O/new_series8_16.txt $O/dfsN_*_15.txt
    $P bcert $O/bcert_L*_*.txt | tail -2
    $P sandwich $O $O/sandwich_L*_H*.txt | tail -2 ;;
  *) echo "unknown stage $1"; exit 2 ;;
esac
