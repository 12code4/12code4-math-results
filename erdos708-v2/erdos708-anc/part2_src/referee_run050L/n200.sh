#!/bin/bash
# Referee: full rerun of the n <= 200 piece (Entry 282 item 3, run with the unguarded cert2) with the guarded cert2g.
# Input pilot050/n200/small200.tsv (= the work050 lines with n <= 200 = the work050L lines with n <= 200, checked by
# worklist_check.py); 4 offsets of stride 4, as the drivers do.  If the edge-buffer guard fired anywhere, that offset
# would exit 3 with a message on stderr (so the unguarded cert2 run would have written past its buffer there).
# Outputs (bulky) in $OUT; compare with compare.py against n200_out.txt.
set -u
BIN=${BIN:-/path/to/scratch/bin}
L=/path/to/runs/pilot050/n200/small200.tsv
OUT=${OUT:-/path/to/scratch/n200}
mkdir -p $OUT
for o in 0 1 2 3; do ( nice -n 19 $BIN/cert2g $L 4 $o > $OUT/n200_o$o.txt 2> $OUT/n200_o$o.err; echo $? > $OUT/n200_o$o.rc ) & done; wait
