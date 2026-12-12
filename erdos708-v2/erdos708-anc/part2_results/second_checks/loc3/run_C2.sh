#!/bin/bash
# second stage, split in two for wall time (replaces the C2 stage of run_all.sh)
B=$1; cd "$(dirname "$0")"
run() { local name=$1; shift; local s=$(date +%s); "$B" "$@" > "$name.txt"; echo "runtime_s=$(( $(date +%s) - s )) args=$*" >> "$name.txt"; }
run run_C2a_c050_n3701-4600_everyk 1 2 3701 4600 1 1 &
run run_C2b_c050_n4601-5277_everyk 1 2 4601 5277 1 1 &
wait
