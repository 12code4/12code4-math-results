#!/bin/bash
D=/mnt/project-files/ice-z3/tw46
cd /home/user/work
TWIST=2 ./ice_tw 4 6 12 20 $D/b2_v_p12.bin 2e-10 > $D/out_p12.txt 2> $D/log_p12.txt
TOP=$(grep "^CW_UPPER " $D/out_p12.txt | awk '{print $2}')
TGT=$(python3 -c "print(repr($TOP*0.99999))")
echo "top $TOP target $TGT $(date -u +%H:%M)"
for p in 11 10 9 8 7 6 5 4 3 2 1 0; do
  TWIST=2 ./ice_tw 4 6 $p 40 $D/b2_v_p$p.bin 0 $TGT > $D/out_p$p.txt 2> $D/log_p$p.txt
  echo "p=$p $(grep -E '^CW_UPPER |W_le' $D/out_p$p.txt | tr '\n' ' ') iters=$(grep -c '^it' $D/log_p$p.txt) $(date -u +%H:%M)"
done
echo DONE
