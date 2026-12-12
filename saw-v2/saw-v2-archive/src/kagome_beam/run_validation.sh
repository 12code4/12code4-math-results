#!/usr/bin/env bash
# Validation of the beam-truncated top span of bridges_per.c on kagome (Claude, 2026-11-26).
# Usage (from the repo root): bash problems/saw/src/kagome_beam/run_validation.sh BPER BPER_BASE OUTDIR
#   BPER      = gcc -O2 -fopenmp -frounding-math build of the new src/bridges_per.c
#   BPER_BASE = the same build of bridges_per.c before the BEAM section (commit 647615b / sha256 4fd973b0...)
# One core (taskset), <= 5 GB (ulimit -v).
set -u
BPER=$1; BASE=$2; OUT=$3
LAT=problems/saw/src/lattices/kagome36.lat
X=0x1.919ca3ab7fda7p-2            # the x of Entry 28's W = 21 certificate
ulimit -v 5000000
CPU=${CPU:-0}
run() { local f=$1; shift; echo "## $(date -u +%FT%TZ) $*" > "$f"
  python3 -c "import resource,subprocess,sys,time;t=time.time();r=subprocess.run(sys.argv[1:]);u=resource.getrusage(resource.RUSAGE_CHILDREN);print(f'## rtime wall={time.time()-t:.1f}s user={u.ru_utime:.1f}s maxrss={u.ru_maxrss/1024:.0f}MB rc={r.returncode}',flush=True)" \
    taskset -c $CPU "$@" >> "$f" 2>&1; }
# (A) beam <= exact, every start class, W <= 18, several K (K = 0: no pruning)
for i in 0 1 2; do
  run $OUT/beamval_W18_start$i.txt "$BPER" $LAT 1 1 1 -1 --threads 1 --starts $i --beamval 18 $X 0,1000,30000,300000,1000000
done
# (B) thread independence: threads 1 and 3 (time-shared on one core), W <= 15, all classes
for t in 1 3; do
  run $OUT/beamval_W15_threads$t.txt "$BPER" $LAT 1 1 1 -1 --threads $t --beamval 15 $X 0,2000,50000
  run $OUT/beamcert_W15_threads$t.txt "$BPER" $LAT 1 1 1 -1 --threads $t --beam 20000 --cert 15 $X
done
# (C) beam off: byte-identical output to the pre-BEAM binary (kagome Wmax = 14, --cert and --topskip)
run $OUT/off_cert14_new.txt  "$BPER" $LAT 1 1 1 -1 --threads 1 --cert 14 $X
run $OUT/off_cert14_base.txt "$BASE" $LAT 1 1 1 -1 --threads 1 --cert 14 $X
run $OUT/off_skip14_new.txt  "$BPER" $LAT 1 1 1 -1 --threads 1 --topskip 2 --cert 14 $X
run $OUT/off_skip14_base.txt "$BASE" $LAT 1 1 1 -1 --threads 1 --topskip 2 --cert 14 $X
echo "## $(date -u +%FT%TZ) validation done" >> $OUT/beamval_W18_start2.txt
