#!/bin/bash
cd "$(dirname "$0")"
( while [ ! -f gx10_repA.done ]; do sleep 5; done
  timeout 420 nice -n 19 python3 sound_sample.py 7 ../rep_n9.txt:20:25 ../rep_n10.txt:8:20 ../rep_n11.txt:8:20 > sound.out 2>&1
  s=$(date +%s); timeout ${1:-900} nice -n 19 ./ref_hmax 16 < rep11_restA.txt > gx11_restA.out; echo "exit $? secs $(( $(date +%s) - s ))" > gx11_restA.done ) &
( while [ ! -f gx10_repB.done ]; do sleep 5; done; s=$(date +%s); timeout ${2:-1200} nice -n 19 ./ref_hmax 16 < rep11_restB.txt > gx11_restB.out; echo "exit $? secs $(( $(date +%s) - s ))" > gx11_restB.done ) &
wait
