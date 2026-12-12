#!/usr/bin/env bash
# Kagome Wmax = 21 with the class-2 top span skipped (lower bound 0), at a given x (round 2, Claude, 2026-11-26).
# Start classes 0 and 1 evaluate W = 21 (65M states, ~3 GB); start class 2 stops at W = 20 two-sided
# (its W = 21 strip has ~3.3e8 states, ~14 GB, out of reach here).  One core, 4.4 GB cap.
# Usage (from the repo root): bash .../run_kagome_w21.sh BPER OUTDIR TAG XHEX
set -u
BPER=$1; OUT=$2; TAG=$3; X=$4
LAT=problems/saw/src/lattices/kagome36.lat
ulimit -v 4400000
for i in 0 1 2; do
  f=$OUT/kagome_W21p_${TAG}_start$i.txt
  echo "## $(date -u +%FT%TZ) start: bper $LAT 1 1 1 -1 --threads 1 --starts $i --topskip 2 --cert 21 $X" > "$f"
  python3 -c "import resource,subprocess,sys,time;t=time.time();r=subprocess.run(sys.argv[1:]);u=resource.getrusage(resource.RUSAGE_CHILDREN);print(f'## rtime wall={time.time()-t:.1f}s user={u.ru_utime:.1f}s maxrss={u.ru_maxrss/1024:.0f}MB rc={r.returncode}',flush=True)" \
    "$BPER" $LAT 1 1 1 -1 --threads 1 --starts $i --topskip 2 --cert 21 "$X" >> "$f" 2>&1
  echo "## $(date -u +%FT%TZ) done" >> "$f"
done
