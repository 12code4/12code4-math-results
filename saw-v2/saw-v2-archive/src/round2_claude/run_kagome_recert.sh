#!/usr/bin/env bash
# Kagome W = 20 re-certification at given points x (round 2, Claude, 2026-11-26).
# One core, every start class computed directly (no --sym), each start class a separate process, 4.4 GB cap.
# Usage (from the repo root):
#   bash problems/saw/src/round2_claude/run_kagome_recert.sh BPER OUTDIR TAG XHEX [TAG XHEX ...]
# BPER = bridges_per.c built with: gcc -O2 -fopenmp -frounding-math -o bper problems/saw/src/bridges_per.c -lm
set -u
BPER=$1; OUT=$2; shift 2
LAT=problems/saw/src/lattices/kagome36.lat
ulimit -v 4400000
while [ $# -ge 2 ]; do
  TAG=$1; X=$2; shift 2
  for i in 0 1 2; do
    f=$OUT/kagome_W20_${TAG}_start$i.txt
    echo "## $(date -u +%FT%TZ) start: bper $LAT 1 1 1 -1 --threads 1 --starts $i --cert 20 $X" > "$f"
    python3 -c "import resource,subprocess,sys,time;t=time.time();r=subprocess.run(sys.argv[1:]);u=resource.getrusage(resource.RUSAGE_CHILDREN);print(f'## rtime wall={time.time()-t:.1f}s user={u.ru_utime:.1f}s maxrss={u.ru_maxrss/1024:.0f}MB rc={r.returncode}',flush=True)" \
      "$BPER" $LAT 1 1 1 -1 --threads 1 --starts $i --cert 20 "$X" >> "$f" 2>&1
    echo "## $(date -u +%FT%TZ) done" >> "$f"
  done
done
