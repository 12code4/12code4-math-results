#!/bin/bash
# slot-2 queue: runs jobs one after another, nice 19
cd /path/to/scratch/refband060
while kill -0 1152 2>/dev/null; do sleep 5; done
echo "start loc $(date)" >> out/queue2.log
tail -n +843 loc/loc060_in.txt | nice -19 bin/loc >> loc/loc060_out.txt
echo "start cov065 $(date)" >> out/queue2.log
(cd cov && nice -19 python3 cov.py 065 15 239 ../out/thr065_mine.tsv 129)
echo "start d3y sweeps $(date)" >> out/queue2.log
chk/sweep.sh D3Y "13/20 240" >> out/d3y_sweep.txt 2>&1
chk/sweep.sh D3Y "31/50 269" >> out/d3y_sweep.txt 2>&1
chk/sweep.sh D3Y "3/5 290" >> out/d3y_sweep.txt 2>&1
echo "done $(date)" >> out/queue2.log
