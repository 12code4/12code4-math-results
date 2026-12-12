#!/usr/bin/env bash
# Kagome Wmax = 21, FULL top span (Claude, 2026-11-26): start classes 0 and 1 as in Entry 28 (exact transfer
# matrix; W = 21 lower-only pass), start class 2 with its W = 21 top span from the memory-lean tables (--lean,
# K = 0: every state, no pruning) instead of --topskip 2.  One core, <= 5 GB, one process per start class.
# Usage (from the repo root): bash .../run_kagome_w21_lean.sh BPER OUTDIR TAG XHEX [CLASSES]
set -u
BPER=$1; OUT=$2; TAG=$3; X=$4; CL=${5:-"0 1 2"}
LAT=problems/saw-connective/src/lattices/kagome36.lat
ulimit -v 5000000
CPU=${CPU:-0}
for i in $CL; do
  f=$OUT/kagome_W21L_${TAG}_start$i.txt
  if [ "$i" = 2 ]; then EXTRA="--lean --beamcls 2"; else EXTRA=""; fi
  echo "## $(date -u +%FT%TZ) start: bper $LAT 1 1 1 -1 --threads 1 --starts $i $EXTRA --cert 21 $X" > "$f"
  python3 -c "import resource,subprocess,sys,time;t=time.time();r=subprocess.run(sys.argv[1:]);u=resource.getrusage(resource.RUSAGE_CHILDREN);print(f'## rtime wall={time.time()-t:.1f}s user={u.ru_utime:.1f}s maxrss={u.ru_maxrss/1024:.0f}MB rc={r.returncode}',flush=True)" \
    taskset -c $CPU "$BPER" $LAT 1 1 1 -1 --threads 1 --starts $i $EXTRA --cert 21 "$X" >> "$f" 2>&1
  echo "## $(date -u +%FT%TZ) done" >> "$f"
done
