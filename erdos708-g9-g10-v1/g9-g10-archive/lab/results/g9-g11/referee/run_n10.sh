#!/bin/bash
cd "$(dirname "$0")"
deadline=$(( $(date +%s) + 2520 ))   # ~42 min from launch
( s=$(date +%s); timeout 2400 nice -n 19 ./ref_hmax 14 < rep10_partA.txt > gx10_repA.out; echo "A exit $? secs $(( $(date +%s) - s ))" > gx10_repA.done ) &
( while [ ! -f gx11_rep.done ]; do sleep 10; done
  s=$(date +%s); left=$(( deadline - s )); [ $left -lt 60 ] && left=60
  timeout $left nice -n 19 ./ref_hmax 14 < rep10_partB.txt > gx10_repB.out; echo "B exit $? secs $(( $(date +%s) - s ))" > gx10_repB.done ) &
wait
