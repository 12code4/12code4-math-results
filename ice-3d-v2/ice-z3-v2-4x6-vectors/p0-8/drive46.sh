#!/bin/bash
# Regenerate the untwisted 4x6 test vectors for blocks p=0..8 (lost from run46c/), then exact check with check5tw/tw.c at b=0 (= check4/tw.c).
D=/home/user/ice46; TGT=$(python3 -c "print(repr(5200017809.5542893*0.99999))")
echo "target $TGT start $(date -u +%H:%M)"
for p in 8 7 6 5 4 3 2 1 0; do
  TWIST=0 /home/user/icetw/work/ice_tw 4 6 $p 40 $D/v_p$p.bin 0 $TGT > $D/out_p$p.txt 2> $D/log_p$p.txt
  echo "p=$p $(grep -E '^CW_UPPER ' $D/out_p$p.txt) iters=$(grep -c '^it' $D/log_p$p.txt) $(date -u +%H:%M)"
  /home/user/icetw/check5tw/tw_omp cert 4 6 0 $p $D/v_p$p.bin $D/exact/p$p > $D/exact/p$p.log 2>&1
  grep -h "exact max" $D/exact/p$p.cand
done
sha256sum v_p*.bin > SHA256SUMS; echo "DONE $(date -u +%H:%M)"
