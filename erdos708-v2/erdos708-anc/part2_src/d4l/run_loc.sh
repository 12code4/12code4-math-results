#!/bin/bash
# d4l: S27's Prop LOC (k >= n+2, m >= 3) by the existing scanner below23/locscan.py (cntlow/cnt.py loc_block, exact
# integers, unchanged), on [lo, hi] in chunks; each chunk is its own run (one core, nice 19, under ~30 min).
# usage: run_loc.sh c lo hi chunk tag   -> results/hall_dec3/d4l/loc/<tag>_<lo>_<hi>.txt per chunk
export PYTHONDONTWRITEBYTECODE=1
c=$1; lo=$2; hi=$3; ch=$4; tag=$5
R=/path/to/erdos-708/results/hall_dec3/d4l/loc; mkdir -p $R
cd /path/to/erdos-708/src/hall_dec3/below23
a=$lo
while [ $a -le $hi ]; do
  b=$((a + ch - 1)); [ $b -gt $hi ] && b=$hi
  timeout 1800 nice -n 19 python3 -B locscan.py $c $a $b > $R/${tag}_${a}_${b}.txt 2>&1 || echo "TIMEOUT or error" >> $R/${tag}_${a}_${b}.txt
  a=$((b + 1))
done
