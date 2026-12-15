#!/bin/sh
# Erdos #708, small range of g(9) <= 12: resumable driver for the own search (2026-12-13, Claude).
# NOTES: results/g9-g11/small-search/NOTES.txt.  Plain C + python3, no packages.
# On the owner's PC run it only with `pc status` ON and through the pcjob wrapper (CLAUDE.md).
#
# usage: sh run_small_search.sh OUTDIR [MLO MHI [BLOCK [JOBS]]]
#   defaults 13 164 8 2.  Each stage writes a .done marker and is skipped when rerun.
#   Stage 1: search per M block      -> OUTDIR/leaves_<lo>_<hi>.txt (+ stats_<lo>_<hi>.txt)
#   Stage 2: dedupe all leaves       -> OUTDIR/all_reps.txt, all_D.txt, all_anti_reps.txt
#   Stage 3: g7f_window2 12 on every distinct (M, e), chunks of 50     -> OUTDIR/chk_<hash>/g7_*.out
#   Stage 4: hexact dec 12 on every distinct (M, e), chunks of 50      -> OUTDIR/chk_<hash>/hex_*.out
#   Summary: counts of OK / FAIL / CAP.  A FAIL is a counterexample to g(9) <= 12 (window in
#   the output line); report it at once.
# Measured on the cloud container (1 core): stage 1 for 13..164 took 701 s; stage 3 about
# 0.05 s per vector; stage 4 (hexact) 0.1 s .. minutes per vector, slowest for 88 <= M <= 120
# (see RESULT.txt).  Only the hexact stage of the full range needs a batch job.
# To check only part of a leaf list (e.g. the vectors hexact has not done yet), put those leaf
# lines in OUTDIR/leaves_extra.txt and set MLO > MHI so that stage 1 does nothing.
set -e
OUT=${1:?outdir}; MLO=${2:-13}; MHI=${3:-164}; BLOCK=${4:-8}; JOBS=${5:-2}
HERE=$(cd "$(dirname "$0")" && pwd); SRC=$HERE/..
mkdir -p "$OUT"; cd "$OUT"
[ -x ./g9small ] || cc -O2 -o g9small "$HERE/g9small_search_claude.c"
[ -x ./hexact ]  || cc -O2 -o hexact "$SRC/refg8_hexact_m2_claude.c"
[ -x ./g7fw2 ]   || cc -O2 -o g7fw2 "$SRC/g7f_window2.c"

# stage 1: search, JOBS blocks at a time
lo=$MLO; running=0
while [ "$lo" -le "$MHI" ]; do
  hi=$((lo + BLOCK - 1)); [ "$hi" -gt "$MHI" ] && hi=$MHI
  if [ ! -f "done_search_${lo}_${hi}" ]; then
    ( ./g9small "$lo" "$hi" > "leaves_${lo}_${hi}.txt" 2> "stats_${lo}_${hi}.txt" && touch "done_search_${lo}_${hi}" ) &
    running=$((running + 1))
    if [ "$running" -ge "$JOBS" ]; then wait; running=0; fi
  fi
  lo=$((hi + 1))
done
wait

# stage 2: dedupe (always redone; cheap)
cat leaves_*.txt > all_leaves.txt
python3 -I "$HERE/g9small_dedupe_claude.py" all_leaves.txt all | tee dedupe.log

# stage 3 and 4: exact checkers on every distinct (M, e), in chunks of 50 lines with .done markers
# (directory keyed by the sha256 of all_reps.txt, so a changed leaf list is checked afresh).
H=$(python3 -I -c "import hashlib;print(hashlib.sha256(open('all_reps.txt','rb').read()).hexdigest()[:16])")
CH=chk_$H; mkdir -p "$CH"
[ -f "$CH/split.done" ] || { awk -v d="$CH" '{f=sprintf("%s/D_%05d.txt", d, int((NR-1)/50)); print > f}' all_D.txt;
                             awk -v d="$CH" '{f=sprintf("%s/S_%05d.txt", d, int((NR-1)/50)); print > f}' all_reps.txt;
                             touch "$CH/split.done"; }
running=0
for f in "$CH"/D_*.txt; do
  b=$(basename "$f" .txt | sed 's/^D_//')
  if [ ! -f "$CH/g7_$b.done" ]; then
    ( ./g7fw2 12 < "$f" > "$CH/g7_$b.out" && touch "$CH/g7_$b.done" ) &
    running=$((running + 1)); if [ "$running" -ge "$JOBS" ]; then wait; running=0; fi
  fi
done
wait; running=0
for f in "$CH"/S_*.txt; do
  b=$(basename "$f" .txt | sed 's/^S_//')
  if [ ! -f "$CH/hex_$b.done" ]; then
    ( ./hexact dec 12 < "$f" > "$CH/hex_$b.out" && touch "$CH/hex_$b.done" ) &
    running=$((running + 1)); if [ "$running" -ge "$JOBS" ]; then wait; running=0; fi
  fi
done
wait

echo "distinct (M,e): $(wc -l < all_reps.txt)"
echo "g7f_window2:"; cat "$CH"/g7_*.out | grep -o ' OK \| FAIL \| CAP ' | sort | uniq -c
echo "hexact:";      cat "$CH"/hex_*.out | grep -o 'OK nodes\|FAIL x' | sort | uniq -c
grep -h FAIL "$CH"/g7_*.out "$CH"/hex_*.out || echo "no FAIL"
