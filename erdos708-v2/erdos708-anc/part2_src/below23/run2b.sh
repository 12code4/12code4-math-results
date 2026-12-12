#!/bin/bash
# below23 batch 2b: remainder of run2.sh (run2 stopped after c = 1/2 to drop the redundant float D2c/D1 sweeps).
export PYTHONDONTWRITEBYTECODE=1
S=/path/to/erdos-708/src/hall_dec3/below23
R=/path/to/erdos-708/results/hall_dec3/below23
cd $S
for c in 0.49 0.48119047619047619; do for r in D2n D3k3 D3k3v D4k3 D4k3v; do nice -n 19 python3 dqy.py $r $c sweep 40 400000; done; done >> $R/run2/dqy.txt 2>&1
for c in 11/20 1/2 49/100 2021/4200; do
  nice -n 19 python3 locD.py $c 60,80,100,120,140,160,180,200,250,300,400,600,800,1200,1600,2400,3200,4800
done > $R/run2/locD_sample.txt 2>&1
echo done > $R/run2/DONE
