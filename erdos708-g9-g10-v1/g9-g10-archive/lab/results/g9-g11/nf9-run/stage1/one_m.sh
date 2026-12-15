#!/bin/sh
# one_m.sh BIN MD5 M : run one M of stage 1 (see run_chunk.sh); writes out/<M>.txt atomically.
# GMAX (env, default 9): depth of the leaf certificate CERT. Any depth is sound; a lower one only leaves more sets
# for stage 1.5/1.6. Entry 290: GMAX=2 is 1.7-24x faster with the same leaves at 4 of 5 test M.
BIN=$1; MD5=$2; M=$3; s=$(date +%s)
"$BIN" $M $M -nf9 -gmax ${GMAX:-9} > tmp/$M.o 2> tmp/$M.e; rc=$?
n=$(grep -c "^L " tmp/$M.o)
{ echo "R $M rc=$rc secs=$(( $(date +%s) - s )) leaves=$n bin=$MD5 gmax=${GMAX:-9}"; grep "^L " tmp/$M.o || true; } > out/$M.txt.part
# only a clean finish counts as done (code referee 2ee0486); otherwise keep a .bad record and rerun later
if [ "$rc" -eq 0 ] && grep -q "^S " tmp/$M.e; then mv out/$M.txt.part out/$M.txt; rm -f out/$M.bad; else mv out/$M.txt.part out/$M.bad; fi
rm -f tmp/$M.o tmp/$M.e
