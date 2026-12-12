#!/bin/sh
# Reproduce results/hall_dec3/hs4/ (run from results/hall_dec3/hs4/). One core, nice 19; total < 5 min.
S=../../../src/hall_dec3/hs4
for c in 11/20 14/25 57/100 29/50 59/100 3/5 13/20 2/3 7/10; do
  t=$(echo $c | tr / _)
  nice -19 python3 $S/hs4cert.py   $c 16 1200 > A_c$t.txt
  nice -19 python3 $S/hs4cert_b.py $c 16 1200 > B_full_c$t.txt
done
nice -19 python3 $S/g_hs4.py 3/10 1 16,20,24,28,32,36,40,48 40 8 1 > G_small.txt
nice -19 python3 $S/g_hs4.py 11/20 3/5 100,123,150,172,177,178,200,240 5 3 2 > G_mid.txt
