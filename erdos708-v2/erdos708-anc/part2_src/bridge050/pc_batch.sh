#!/bin/bash
# PC job: run one batch of the n^2/2 bridge list (bridge050_OV) with cert2g, 8 processes, then check the output.
# usage (from the repo root): bash problems/erdos-708/src/hall_dec3/bridge050/pc_batch.sh b007 [procs] [chunks]
# chunks (default = procs): the list is split into that many strided pieces, at most procs running at once;
# more chunks than procs means less work is lost if the machine restarts.
# Needs gcc. Writes problems/erdos-708/results/hall_dec3/bridge050/pc/<batch>/ : o<k>.txt.gz, o<k>.err, o<k>.rc, summary.txt.
# Resumable: an offset whose .rc is 0 and whose output is complete is not rerun.
set -u
B=${1:?batch id like b007}; P=${2:-8}; C=${3:-$P}
ROOT=$(git rev-parse --show-toplevel) || exit 2
SRC=$ROOT/problems/erdos-708/src/hall_dec3/bridge050
LST=$ROOT/problems/erdos-708/results/hall_dec3/bridge050/batches/$B.tsv.gz
OUT=$ROOT/problems/erdos-708/results/hall_dec3/bridge050/${BRIDGE_SUB:-pc}/$B   # cloud runs set BRIDGE_SUB=cloud
BLD=$SRC/.build
[ -f "$LST" ] || { echo "no list $LST"; exit 2; }
command -v gcc >/dev/null || { echo "REFUSE: no gcc on this machine; this job needs a C compiler (not installed by the job)"; exit 3; }
WANT=732952f1b344fa1ccc4aee8f202102fb   # first 32 hex of sha256(cert2g.c) = the release source
GOT=$(sha256sum "$SRC/cert2g.c" | cut -c1-32)
[ "$GOT" = "$WANT" ] || { echo "cert2g.c hash $GOT != $WANT"; exit 2; }
mkdir -p "$BLD" "$OUT"
[ -x "$BLD/cert2g" ] || gcc -O2 -o "$BLD/cert2g" "$SRC/cert2g.c" -lm || { echo "build failed"; exit 2; }
gzip -dc "$LST" > "$BLD/$B.tsv"
NL=$(wc -l < "$BLD/$B.tsv")
echo "START $B $(date -u +%FT%TZ) lines=$NL procs=$P chunks=$C host=$(hostname) $(uname -s) commit=$(git rev-parse --short HEAD) bin=$(sha256sum "$BLD/cert2g" | cut -c1-16)" | tee "$OUT/summary.txt"
T0=$(date +%s)
for ((k=0; k<C; k++)); do
  if [ -f "$OUT/o$k.rc" ] && [ "$(cat "$OUT/o$k.rc")" = 0 ] && [ -f "$OUT/o$k.txt.gz" ]; then continue; fi
  while [ "$(jobs -rp | wc -l)" -ge "$P" ]; do sleep 2; done
  ( "$BLD/cert2g" "$BLD/$B.tsv" "$C" "$k" > "$OUT/o$k.txt" 2> "$OUT/o$k.err"; echo $? > "$OUT/o$k.rc"; gzip -f "$OUT/o$k.txt" ) &
done
wait
T1=$(date +%s)
# check: output keys == list keys, X = 0 everywhere, no FAILS columns, all rc 0, empty .err
gzip -dc "$OUT"/o*.txt.gz | awk -F'\t' '{print $1"\t"$2"\t"$3}' | sort > "$BLD/$B.keys.out"
sort "$BLD/$B.tsv" > "$BLD/$B.keys.in"
KEYS=$(cmp -s "$BLD/$B.keys.in" "$BLD/$B.keys.out" && echo equal || echo DIFFER)
XPOS=$(gzip -dc "$OUT"/o*.txt.gz | awk -F'\t' '{ if (match($4, /X=[0-9]+/)) { x = substr($4, RSTART+2, RLENGTH-2) + 0; if (x > 0) c++ } } END { print c + 0 }')
FAILS=$(gzip -dc "$OUT"/o*.txt.gz | awk -F'\t' 'NF > 5 { c++ } END { print c + 0 }')
RCS=$(cat "$OUT"/o*.rc | sort -u | tr '\n' ' ')
ERRB=$(cat "$OUT"/o*.err | wc -c)
SECS=$(gzip -dc "$OUT"/o*.txt.gz | awk -F'\t' '{ s += $5 } END { printf "%.0f", s }')
echo "END $B $(date -u +%FT%TZ) wall=$((T1-T0))s summed_point_s=$SECS keys=$KEYS X_pos_lines=$XPOS fails_lines=$FAILS rcs=$RCS err_bytes=$ERRB" | tee -a "$OUT/summary.txt"
rm -f "$BLD/$B.tsv" "$BLD/$B.keys.in" "$BLD/$B.keys.out"
[ "$KEYS" = equal ] && [ "$XPOS" = 0 ] && [ "$FAILS" = 0 ] && [ "$RCS" = "0 " ] && [ "$ERRB" = 0 ]
