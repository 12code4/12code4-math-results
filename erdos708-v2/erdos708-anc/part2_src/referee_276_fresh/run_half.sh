#!/bin/sh
# Referee 276 fresh: D4P at c = 1/2 with own code. One core, nice 19.
cd "$(dirname "$0")"
T75=../../../results/hall_dec3/half/eve/vvs_q4_d200_s75.txt
OUT=../../../results/hall_dec3/referee_276_fresh
P="nice -n 19 python3 -B d4p_ref.py"
{
echo "## pieces 1/200, table to s = 7.5: failure at 779, pass on every n of [780, 848]"
$P fail 1/2 779 200 $T75 596
$P scan 1/2 780 848 200 $T75
echo "## pieces 1/200, table to s = 7 (c4 above): S44/B.2 intermediate claim, fail 839, pass 840"
$P pass 1/2 839 200 $T75@7
$P pass 1/2 840 200 $T75@7
echo "## pieces 1/20, table to s = 7 (S44 row): fail 848, pass 849"
$P pass 1/2 848 20 $T75@7
$P pass 1/2 849 20 $T75@7
} > $OUT/half_c050_780_848.txt 2>&1
