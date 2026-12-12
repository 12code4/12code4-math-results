#!/usr/bin/env bash
# Certified pass at a given x, one process per start class, sequentially (Claude, machine 3, 2026-11-26):
# spans W < WMAX exact two-sided, the top span WMAX from the memory-lean tables (--lean, no truncation),
# float DB lines at the same x for the next Newton step (--dbtoo).  Run from the worktree root.
# Usage: run_lattice.sh VMEM_KB OUTDIR TAG LATNAME "HA HB SC SD" WMAX XHEX "CLASSES" [EXTRA...]
set -u
VM=$1; OUT=$2; TAG=$3; LAT=$4; HS=$5; WMAX=$6; X=$7; CL=$8; shift 8
BPER=${BPER:-build/bper2}
R=problems/saw-connective/src/arch_m3/run1.sh
for i in $CL; do
  $R "$VM" "$OUT/${LAT}_W${WMAX}_${TAG}_start$i.txt" "$BPER" problems/saw-connective/src/lattices/$LAT.lat $HS \
     --threads ${OMP_NUM_THREADS:-1} --starts $i --lean --dbtoo "$@" --cert "$WMAX" "$X"
done
