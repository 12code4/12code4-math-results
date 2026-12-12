#!/bin/bash
# Certify the lead's twisted vectors: runcert.sh a c b vecdir outdir   (2 threads)
# Sectors P = 0..floor(n/2); sectors n-P follow by complementation T(~a,~b) = T(a,b).
set -e
a=$1; c=$2; b=$3; V=$4; O=$5; n=$((a*c)); mkdir -p "$O"
export OMP_NUM_THREADS=4
for P in $(seq 0 $((n/2))); do
  s0=$(date +%s.%N)
  ./tw_omp cert $a $c $b $P "$V/v_p$P.bin" "$O/p$P" | tee "$O/p$P.log"
  echo "  wall $(echo "$(date +%s.%N) - $s0" | bc)s" | tee -a "$O/p$P.log"
done
python3 finalize.py $n $(for P in $(seq 0 $((n/2))); do echo "$O/p$P.cand"; done) | tee "$O/FINAL_all_sectors.txt"
