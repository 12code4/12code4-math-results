#!/bin/sh
# Referee 276 fresh: every-n sweeps with own D4P code. Two jobs, one core each, nice 19.
cd "$(dirname "$0")"
T7=../../../results/hall_dec3/band055/vvs_q4_d200.txt
T75=../../../results/hall_dec3/half/eve/vvs_q4_d200_s75.txt
OUT=../../../results/hall_dec3/referee_276_fresh
P="nice -n 19 timeout 1750 python3 -B d4p_ref.py"
( export KEX=1
  $P scan 11/20 518 633 200 $T7
  $P scan 14/25 463 517 200 $T7
  $P scan 57/100 451 517 200 $T7
  $P scan 29/50 431 517 200 $T7
  $P scan 59/100 307 517 200 $T7
) > $OUT/sub055_every.txt 2>&1 &
( $P scan 1/2 849 2500 20 $T75@7
  $P list 1/2 20 $T75@7 100000000,1000000000,1000000000000
) > $OUT/half_c050_849_2500_d20.txt 2>&1 &
wait
