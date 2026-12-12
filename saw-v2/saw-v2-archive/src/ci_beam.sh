#!/usr/bin/env bash
# CI driver for bridges_beam.c (GitHub Actions via .github/workflows/c-run.yml; never on the owner's PC).
# Build first:  gcc -O2 -fopenmp -frounding-math -o bb problems/saw/src/bridges_beam.c -lm
# Usage: bash problems/saw/src/ci_beam.sh val | l18 K
set -euo pipefail
D=problems/saw/src
mode=${1:-val}
case "$mode" in
  val)   # beam vs exact at L = 12..15 (K = 0.5, 0.35, 0.25, 0.18, 0.12 x mid-row states; K = 0 at 12-14),
         # thread-count independence at L = 13, throughput and memory on the runner
    ./bb --bcert 12 0x1.8695b38d8404cp-2 --keep 0,98123,68686,49061,35324,23549 | tee v12.txt
    ./bb --bcert 13 0x1.865dab156ddbdp-2 --keep 0,268737,188115,134368,96745,64496 | tee v13.txt
    ./bb --threads 1 --bcert 13 0x1.865dab156ddbdp-2 --keep 134368 | grep -E "^BEAMLOW|^#" | tee v13t1.txt
    ./bb --bcert 14 0x1.862bc9753ed40p-2 --keep 0,739833,517883,369916,266339,177559 | tee v14.txt
    ./bb --bcert 15 0x1.8600385bafb7ep-2 --keep 2046207,1432344,1023103,736634,491089 | tee v15.txt
    for f in v12 v13 v14 v15; do python3 $D/bridges_post.py post $f.txt | grep -v '^STRUCT'; done
    echo "THREADS: 2 threads vs 1 thread, L=13 K=134368:"; grep "^BEAMLOW 13 134368" v13.txt v13t1.txt | cut -c1-60
    ;;
  l18)   # production L = 18, beam K = $2 at the top span; spans <= 17 exact
    ./bb --brun 18 --pred "${3:-2.62812}" --keep "$2" --eps "${4:-1e-8}" | tee run18.txt
    python3 $D/bridges_post.py post run18.txt --cert-out cert18.txt --source "Actions bridges_beam.c --brun 18 K=$2"
    cat cert18.txt
    ;;
  *) echo "unknown mode $mode"; exit 2 ;;
esac
