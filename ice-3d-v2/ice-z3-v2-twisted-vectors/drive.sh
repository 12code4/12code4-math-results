#!/bin/bash
# Regenerate the twisted <(4,0),(2,6)> test vectors from scratch (no start vectors), then exact check.
D=/home/user/icetw/out
cd /home/user/icetw/work
echo "start $(date -u +%H:%M)"
TWIST=2 ./ice_tw 4 6 12 60 $D/b2_v_p12.bin 2e-10 > $D/out_p12.txt 2> $D/log_p12.txt
TOP=$(grep "^CW_UPPER " $D/out_p12.txt | awk '{print $2}')
TGT=$(python3 -c "print(repr($TOP*0.99999))")
echo "top $TOP target $TGT iters=$(grep -c '^it' $D/log_p12.txt) $(date -u +%H:%M)"
for p in 11 10 9 8 7 6 5 4 3 2 1 0; do
  TWIST=2 ./ice_tw 4 6 $p 40 $D/b2_v_p$p.bin 0 $TGT > $D/out_p$p.txt 2> $D/log_p$p.txt
  echo "p=$p $(grep -E '^CW_UPPER |W_le' $D/out_p$p.txt | tr '\n' ' ') iters=$(grep -c '^it' $D/log_p$p.txt) $(date -u +%H:%M)"
done
echo "float done $(date -u +%H:%M)"
mkdir -p $D/exact; cd /home/user/icetw/check5tw
for p in $(seq 0 12); do ./tw_omp cert 4 6 2 $p $D/b2_v_p$p.bin $D/exact/p$p > $D/exact/p$p.log 2>&1; done
python3 finalize.py 24 $D/exact/p*.cand > $D/exact/FINAL.txt
cd $D && sha256sum b2_v_p*.bin > SHA256SUMS
echo "DONE $(date -u +%H:%M)"
