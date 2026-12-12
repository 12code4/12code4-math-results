#!/bin/sh
# Referee 276 fresh: D4P (k <= n + 3) at c = 1/2 for larger n, up to the hand-over 63,735,044. One core, nice 19.
cd "$(dirname "$0")"
T75=../../../results/hall_dec3/half/eve/vvs_q4_d200_s75.txt
OUT=../../../results/hall_dec3/referee_276_fresh
P="nice -n 19 python3 -B chk.py"
{
echo "## pieces 1/200, table to 7.5"
$P at 1/2 200 $T75 849,900,1000,1500,2000,5000,10000,100000,1000000,10000000,63735043,63735044
echo "## pieces 1/20, table to 7 (S44's row)"
$P at 1/2 20 $T75@7 900,1000,2000,5000,10000,100000,1000000,10000000,63735043,63735044
} > $OUT/half_c050_large.txt 2>&1
