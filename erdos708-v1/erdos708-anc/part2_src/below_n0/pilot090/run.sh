#!/bin/bash
# c = 0.9 pilot in this cloud container: all (n, M) with n <= 200, then a 1/100 systematic sample of n > 200
cd "$(dirname "$0")"
start=$(date +%s)
for o in 0 1 2; do ./cert full200.tsv 3 $o > run/full200_$o.txt & done; wait
mid=$(date +%s)
for o in 0 1 2; do ./cert samp100.tsv 3 $o > run/samp100_$o.txt & done; wait
end=$(date +%s)
echo "full200 wall $((mid-start)) s, samp100 wall $((end-mid)) s" > run/wall.txt
