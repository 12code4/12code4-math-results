#!/bin/bash
# Runs of loc3_second.c (compiled with gcc -O2). Started 2026-12-06.
B=$1
cd "$(dirname "$0")"
run() { local name=$1; shift; local s=$(date +%s); "$B" "$@" > "$name.txt"; echo "runtime_s=$(( $(date +%s) - s )) args=$*" >> "$name.txt"; }
run run_A_c050_n140-1500_everyk 1 2 140 1500 2 1 &
run run_B_c050_n1501-20000_kblocks 1 2 1501 20000 2 0 &
run run_C1_c050_n1501-3700_everyk 1 2 1501 3700 1 1 &
wait
run run_C2_c050_n3701-5277_everyk 1 2 3701 5277 1 1 &
wait
