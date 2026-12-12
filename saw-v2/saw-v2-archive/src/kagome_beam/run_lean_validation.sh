#!/usr/bin/env bash
# Validation of the memory-lean top span (--lean) of bridges_per.c on kagome (Claude, 2026-11-26).
# Usage (from the repo root): bash problems/saw/src/kagome_beam/run_lean_validation.sh BPER OUTDIR
# One core (taskset -c $CPU), <= 5 GB (ulimit -v).
set -u
BPER=$1; OUT=$2
LAT=problems/saw/src/lattices/kagome36.lat
X=0x1.919ca3ab7fda7p-2            # the x of Entry 28's W = 21 certificate
ulimit -v 5000000
CPU=${CPU:-0}
run() { local f=$1; shift; echo "## $(date -u +%FT%TZ) $*" > "$f"
  python3 -c "import resource,subprocess,sys,time;t=time.time();r=subprocess.run(sys.argv[1:]);u=resource.getrusage(resource.RUSAGE_CHILDREN);print(f'## rtime wall={time.time()-t:.1f}s user={u.ru_utime:.1f}s maxrss={u.ru_maxrss/1024:.0f}MB rc={r.returncode}',flush=True)" \
    taskset -c $CPU "$@" >> "$f" 2>&1; }
# (A) lean (K = 0: the full matrix; K > 0: value beam on the lean tables) <= exact, every class, W <= 18
for i in 0 1 2; do
  run $OUT/leanval_W18_start$i.txt "$BPER" $LAT 1 1 1 -1 --threads 1 --starts $i --lean --beamval 18 $X 0,30000,1000000
done
# (B) thread independence of the lean path
for t in 1 3; do run $OUT/leancert_W15_threads$t.txt "$BPER" $LAT 1 1 1 -1 --threads $t --lean --cert 15 $X; done
# (C) start class 2 at W = 19, 20 (the largest exact strips that fit): lean against the certified two-sided pass
run $OUT/leanval_W20_start2.txt "$BPER" $LAT 1 1 1 -1 --threads 1 --starts 2 --wmin 19 --lean --beamval 20 $X 0
echo "## $(date -u +%FT%TZ) lean validation done" >> $OUT/leanval_W20_start2.txt
