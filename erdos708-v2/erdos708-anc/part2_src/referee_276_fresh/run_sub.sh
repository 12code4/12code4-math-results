#!/bin/sh
# Referee 276 fresh: [0.55, 0.6) sub-band starts with own D4P code (S38's row: k <= n + 1). One core, nice 19.
cd "$(dirname "$0")"
T7=../../../results/hall_dec3/band055/vvs_q4_d200.txt
OUT=../../../results/hall_dec3/referee_276_fresh
P="nice -n 19 python3 -B chk.py"
export KEX=1
{
echo "## pieces 1/200, table vvs_q4_d200 (s <= 7, c4 above), k <= n + 1"
$P pf 11/20 518 200 $T7
$P at 11/20 200 $T7 519,525,540,560,580,600,620,633
echo "## 0.55 above 633: S38's D4P with pieces 1/20 (table at 1/20 points, s <= 7)"
$P at 11/20 20 $T7 634,700,900,1200,1600,2145
$P pf 14/25 463 200 $T7
$P at 14/25 200 $T7 464,480,500,517
$P pf 57/100 451 200 $T7
$P at 57/100 200 $T7 452,470,490,517
$P pf 29/50 431 200 $T7
$P at 29/50 200 $T7 432,450,480,517
$P pf 59/100 307 200 $T7
$P at 59/100 200 $T7 308,350,400,450,517
} > $OUT/sub055.txt 2>&1
