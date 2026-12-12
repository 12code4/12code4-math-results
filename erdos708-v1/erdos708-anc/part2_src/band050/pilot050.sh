#!/bin/bash
# band050 pilot: stratified sample of work050.tsv (sample050.py), band055/cert2.c (hash-checked, compiled here, unchanged)
# on it with ONE process, nice 19, in pieces of at most 25 min each (timeout), then est050.py.
# usage: pilot050.sh [seed]
set -u
SEED=${1:-50}
S=/path/to/erdos-708/src/hall_dec3/band050; C2=/path/to/erdos-708/src/hall_dec3/band055/cert2.c
D=/path/to/runs/pilot050; L=$D/work050.tsv
RP=/path/to/erdos-708/results/hall_dec3/band050/pilot; mkdir -p $RP
CSHA=569a2913dcc13012c1787b248b5d0770098df0c7e67406c7a947719dc34dd99b
echo "$CSHA  $C2" | sha256sum -c --quiet || { echo "cert2.c differs"; exit 1; }
B=$(mktemp -d); gcc -O2 -o $B/cert2 $C2 || exit 1
python3 -B $S/sample050.py $L $SEED > $RP/pilot_sample050.tsv 2> $RP/pilot_sample050.log
NP=$(wc -l < $RP/pilot_sample050.tsv); K=8                 # 8 slices (stride 8), run one after another
s=$(date +%s); : > $RP/pilot_err050.txt
for ((o=0; o<K; o++)); do
  timeout 1500 nice -n 19 $B/cert2 $RP/pilot_sample050.tsv $K $o > $B/o$o.txt 2>> $RP/pilot_err050.txt
  echo "slice $o rc $? $(( $(date +%s) - s )) s" >> $RP/pilot_wall050.txt
done
sort -t$'\t' -k1,1n -k2,2n $B/o*.txt > $RP/pilot_out050.txt
echo "pilot: $NP sample points, $(wc -l < $RP/pilot_out050.txt) output lines, wall $(( $(date +%s) - s )) s on 1 proc, $(date -u +%FT%TZ)" >> $RP/pilot_wall050.txt
rm -rf $B
python3 -B $S/est050.py $L $RP/pilot_sample050.tsv $RP/pilot_out050.txt > $RP/estimate050.txt; cat $RP/estimate050.txt
