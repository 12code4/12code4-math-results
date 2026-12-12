#!/bin/bash
# Referee helper: run one program on each line of a list separately with a per-point time limit (2 processes, nice 19).
# usage: run_each.sh BIN list out.txt TLIMIT [ENV=VAL]   -> out.txt (stdout lines), out.txt.err (stderr lines), out.txt.to (timeouts)
BIN=$1; L=$2; OUT=$3; TL=$4; EV=${5:-X_NONE=0}
T=$(mktemp -d); : > $OUT; : > $OUT.err; : > $OUT.to
one() { f=$(mktemp -p $T); echo "$1" > $f
  if env $EV timeout $TL nice -n 19 $BIN $f 1 0 > $f.o 2> $f.e; then cat $f.o >> $OUT; cat $f.e >> $OUT.err; else echo "$1" >> $OUT.to; fi; rm -f $f $f.o $f.e; }
export -f one; export BIN T OUT TL EV
grep -v '^\s*$' $L | xargs -P 2 -I{} bash -c 'one "{}"'
rm -rf $T
