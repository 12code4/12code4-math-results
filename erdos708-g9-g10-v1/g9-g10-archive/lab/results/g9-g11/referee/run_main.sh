#!/bin/bash
cd "$(dirname "$0")"
( start=$(date +%s); timeout 2400 nice -n 19 ./ref_hmax 14 < rep10_shuf.txt > gx10_rep.out; echo "n10 reps exit $? secs $(( $(date +%s) - start ))" > gx10_rep.done ) &
( start=$(date +%s)
  timeout 600 nice -n 19 ./ref_hmax 13 < tvres_sample_n9.txt > tvs_n9.out
  timeout 600 nice -n 19 ./ref_hmax 14 < tvres_sample_n10.txt > tvs_n10.out
  timeout 900 nice -n 19 ./ref_hmax 16 < tvres_sample_n11.txt > tvs_n11.out
  echo "tvres samples secs $(( $(date +%s) - start ))" > tvs.done
  start=$(date +%s); timeout 1500 nice -n 19 ./ref_hmax 16 < rep11_sample.txt > gx11_rep.out; echo "n11 sample exit $? secs $(( $(date +%s) - start ))" > gx11_rep.done ) &
wait
