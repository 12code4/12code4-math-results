#!/bin/bash
# Cloud runner for the n^2/2 bridge: runs batches in order (smallest n first) with pc_batch.sh, BRIDGE_SUB=cloud.
# usage (repo root): bash problems/erdos-708/src/hall_dec3/bridge050/cloud_run.sh first_idx last_idx [procs]
# After each batch: copies results to the shared folder and appends a line to cloud/ledger.tsv. Stops at the first failing batch.
set -u
A=${1:?first}; Z=${2:?last}; P=${3:-4}
ROOT=$(git rev-parse --show-toplevel) || exit 2
R=$ROOT/problems/erdos-708/results/hall_dec3/bridge050
SH=${SHADOW:-/tmp/bridge050_shadow}
mkdir -p "$R/cloud" "$SH"
for ((i=A; i<=Z; i++)); do
  B=$(printf 'b%03d' $i)
  if grep -q "^$B	done" "$R/cloud/ledger.tsv" 2>/dev/null; then continue; fi
  BRIDGE_SUB=cloud bash "$ROOT/problems/erdos-708/src/hall_dec3/bridge050/pc_batch.sh" "$B" "$P" "$((4*P))"; rc=$?
  END=$(grep '^END' "$R/cloud/$B/summary.txt" | tail -1)
  if [ $rc = 0 ]; then st=done; else st=FAILED; fi
  printf '%s\t%s\t%s\t%s\n' "$B" "$st" "$(date -u +%FT%TZ)" "$END" >> "$R/cloud/ledger.tsv"
  mkdir -p "$SH/$B" && cp "$R/cloud/$B"/* "$SH/$B/" && cp "$R/cloud/ledger.tsv" "$SH/"
  [ $rc = 0 ] || { echo "STOP: $B rc=$rc"; exit 1; }
done
echo ALLDONE $A $Z
