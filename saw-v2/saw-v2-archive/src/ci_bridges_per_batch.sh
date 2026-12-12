#!/usr/bin/env bash
# Batch driver for c-run.yml (run from the repo root after building ./bper).
# Each argument is one lane "NAME:BUDGET_SECONDS[:EXTRA PIPELINE ARGS]" ; lanes separated by spaces run in
# parallel (OMP_NUM_THREADS=$LANE_THREADS each), lattices inside a lane separated by '+' run sequentially.
# At the end prints all lane logs and, for every lattice, the certificate of its largest certified span.
#   LANE_THREADS (default 1), LANE_VMEM_KB (optional per-lane ulimit -v)
set -u
D=problems/saw/src
echo "# build: gcc -O2 -fopenmp -frounding-math -o bper $D/bridges_per.c -lm"
echo "# machine: $(nproc) cores, $(free -g | awk '/Mem:/{print $2}') GB; date $(date -u +%FT%TZ)"
./bper $D/lattices/square.lat 1 0 0 1 --selftest | tail -1
mkdir -p ciout
lane=0
for L in "$@"; do
  lane=$((lane+1))
  (
    [ -n "${LANE_VMEM_KB:-}" ] && ulimit -v $LANE_VMEM_KB   # a lane that runs out of memory fails gracefully
    IFS='+' read -ra JOBS <<< "$L"
    for J in "${JOBS[@]}"; do
      NAME=${J%%:*}; REST=${J#*:}; BUD=${REST%%:*}; EXTRA=""
      [ "$REST" != "$BUD" ] && EXTRA=${REST#*:}
      echo "## lane $lane: $NAME budget $BUD extra [$EXTRA] start $(date -u +%T)"
      eval OMP_NUM_THREADS=${LANE_THREADS:-1} python3 $D/bridges_per_pipeline.py ./bper $D/lattices $NAME $BUD ciout/$NAME $EXTRA
      echo "## lane $lane: $NAME end $(date -u +%T)"
    done
  ) 2>&1 | tee ciout/lane$lane.log | sed -u "s/^/[lane$lane] /" &
done
wait

for NAME in $(ls ciout | grep '_cert.txt$' | sed 's/_W[0-9]*_cert.txt$//' | sort -u); do
  BEST=$(grep -l "result: CERTIFIED" ciout/${NAME}_W*_cert.txt | sed "s|^ciout/${NAME}_W||; s/_cert.txt$//" | sort -n | tail -1)
  [ -z "$BEST" ] && { echo "=================== $NAME: no certified span"; continue; }
  echo "=================== certificate $NAME W=$BEST"
  cat ciout/${NAME}_W${BEST}_cert.txt
  echo "=================== raw tail $NAME W=$BEST"
  grep -v '^CERT\|^LOW\|^DB\|^DUAL' ciout/${NAME}_W${BEST}.txt | tail -40
done
