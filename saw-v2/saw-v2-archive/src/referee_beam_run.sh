#!/bin/bash
# Beam referee (Claude, 2026-11-26): beam LOW of span L at many K vs exact two-sided brackets.
# One core (taskset -c 0).  Usage: bash referee_beam_run.sh BUILD_DIR OUT_DIR [LMAX]
# BUILD_DIR holds bb (bridges_beam.c) and bt (bridges_tm.c), both built with
#   gcc -O2 -fopenmp -frounding-math -o {bb,bt} {bridges_beam.c,bridges_tm.c} -lm
set -e
B=$1; O=$2; LMAX=${3:-12}
X=0x1.85a1d92218969p-2                     # x_c of the span-18 certificate
declare -A MID=([2]=14 [3]=34 [4]=84 [5]=212 [6]=544 [7]=1416 [8]=3730 [9]=9926 [10]=26646 [11]=72074 [12]=196246)
for L in $(seq 2 $LMAX); do
  m=${MID[$L]}
  ks="0"
  for f in 0.9 0.7 0.5 0.3 0.1 0.03; do k=$(python3 -c "print(int($f*$m))"); [ "$k" -ge 1 ] && ks="$ks,$k"; done
  ks="$ks,10,3,1"
  taskset -c 0 "$B/bt" --threads 1 --cert $L $X > "$O/bt_cert_L$L.txt"
  taskset -c 0 "$B/bb" --threads 1 --bcert $L $X --keep $ks --brows 450 > "$O/bb_bcert_L$L.txt"
  echo "L=$L done $(date +%T)"
done
# thread / schedule independence and a different partition hash, at L = 11, K = 0.3 mid
taskset -c 0 "$B/bb" --threads 1 --bcert 11 $X --keep 21622,0 --brows 300 | grep BEAMLOW > "$O/bb_threads1_L11.txt"
taskset -c 0 "$B/bb" --threads 3 --bcert 11 $X --keep 21622,0 --brows 300 | grep BEAMLOW > "$O/bb_threads3_L11.txt"
taskset -c 0 "$B/bb" --threads 1 --seed 0x123456789 --bcert 11 $X --keep 21622,0 --brows 300 | grep BEAMLOW > "$O/bb_seed2_L11.txt"
echo "all done $(date +%T)"
