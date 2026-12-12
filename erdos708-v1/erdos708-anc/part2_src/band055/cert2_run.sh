#!/bin/bash
# Run cert.c (88fd6a02, hash-checked) and/or cert2 on a list file with P processes (stride P), nice 19.
# usage: cert2_run.sh {cert|cert2} list out [P]     (out gets all lines, unsorted; out.err gets stderr)
set -u
WHICH=$1; L=$2; OUT=$3; P=${4:-2}
SRC=/path/to/erdos-708/src/hall_dec3
CSHA=411619e307a9556a90918825e340460da3e0361bdfe49c60e166b8c6ae595cf4
BIN=$(mktemp -d)
case $WHICH in
  cert) echo "$CSHA  $SRC/below_n0/pilot090/cert.c" | sha256sum -c --quiet || { echo "cert.c differs from 88fd6a02"; exit 1; }
        gcc -O2 -o $BIN/x $SRC/below_n0/pilot090/cert.c || exit 1 ;;
  cert2) gcc -O2 -o $BIN/x $SRC/band055/cert2.c || exit 1 ;;
  *) echo "usage"; exit 1 ;;
esac
: > $OUT; : > $OUT.err
for ((o=0; o<P; o++)); do nice -n 19 $BIN/x $L $P $o > $OUT.part$o 2>> $OUT.err & done; wait
cat $OUT.part* > $OUT; rm -f $OUT.part*; rm -rf $BIN
