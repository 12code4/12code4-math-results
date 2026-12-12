#!/usr/bin/env bash
# Item (5): bridges_tri_post.py must reject a certificate whose lower-only span is not the top one.
# Doctored copies of the committed brun11_K688357 log (outside the repo); each must NOT print POST ALL OK.
#   a: CERT 11 5 replaced by a LOW 11 5 line (same lower end): two lower-only spans {5, 11}
#   b: as a, and the top span's LOW turned into a CERT with a huge upper end: lower-only span {5}
#   c: CERT 11 5 deleted: span 5 missing
#   d: control: the unmodified log (must print POST ALL OK)
# Every case is run with python3 and python3 -O (asserts stripped).
set -uo pipefail
D=$(cd "$(dirname "$0")/../.." && pwd)
T=${TMPD:?set TMPD to a scratch directory}
src=$D/results/tri_beam/brun11_K688357.txt
post=$D/src/bridges_tri_post.py
awk '$1=="CERT" && $2==11 && $3==5 {print "LOW 11 5", $4, $8; next} {print}' $src > $T/a.txt
awk '$1=="CERT" && $2==11 && $3==5 {print "LOW 11 5", $4, $8; next}
     $1=="LOW" && $2==11 && $3==11 {print "CERT 11 11", $4, "0x1p+10", "0x1p-60", "0x1p-1", $5; next} {print}' $src > $T/b.txt
awk '!($1=="CERT" && $2==11 && $3==5)' $src > $T/c.txt
cp $src $T/d.txt
for c in a b c d; do
  for py in "python3" "python3 -O"; do
    out=$($py $post post $T/$c.txt 2>&1 | tail -3 | tr '\n' ' ' | cut -c1-260)
    echo "case $c ($py): $out"
  done
done
