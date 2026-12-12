#!/usr/bin/env bash
# Referee round 2 (machine 3, 2026-11-27): adversarial tests of --lean2load.  Run from the worktree root.
#   OLD = binary of the refereed source (76e2cd82), NEW = binary of today's source (da34d66a).
#   R1  no flag: NEW = OLD (XC/CERT/LOW/DB lines), 3.3.4.3.4 and 3.3.3.4.4, all start classes, --cert 13 / 11
#   R2  lean2load = build: tables of the top span W saved in a run --cert W, then used as two-sided span W of a
#       --cert W+2 run (two classes, two lattices); also with --leanload for the top span at the same time
#   R3  refusals: a file of another class renamed into place; a file of another span renamed; a file of another
#       lattice with the same N, C, height and offsets (4.8.8 into 3.3.4.3.4) -- does the header catch it?
#   R4  a loaded file whose header claims "not closed" (counter patched and checksum recomputed) is refused
set -u
ulimit -v 600000; export OMP_NUM_THREADS=1
OLD=${OLD:-build/bper}; NEW=${NEW:-build/bper_new}; T=$1; rm -rf $T; mkdir -p $T
LD=problems/saw/src/lattices
f() { grep -E "^(XC|CERT|LOW|DB) " "$1"; }
run() { nice -n 19 "$@" 2>&1; }
for spec in "3-3-4-3-4 0x1.319ce0a25d9b7p-2 13 9 0 1 2 3" "3-3-3-4-4 0x1.3365905a7f62ap-2 11 7 0 1"; do
  set -- $spec; lat=$1; X=$2; W=$3; L2=$4; shift 4
  for i in "$@"; do
    run $OLD $LD/$lat.lat 0 1 1 0 --threads 1 --starts $i --lean --dbtoo --lean2 $L2 --cert $W $X > $T/o_${lat}_$i.txt
    run $NEW $LD/$lat.lat 0 1 1 0 --threads 1 --starts $i --lean --dbtoo --lean2 $L2 --cert $W $X > $T/n_${lat}_$i.txt
    cmp -s <(f $T/o_${lat}_$i.txt) <(f $T/n_${lat}_$i.txt) && r=identical || r=DIFFER
    echo "R1 $lat i=$i --cert $W: no-flag NEW vs OLD $r ($(f $T/n_${lat}_$i.txt | wc -l) lines)"
  done
done
for spec in "3-3-4-3-4 0x1.319ce0a25d9b7p-2 13 9 0" "3-3-4-3-4 0x1.319ce0a25d9b7p-2 13 9 1" "3-3-3-4-4 0x1.3365905a7f62ap-2 11 7 0" "3-3-3-4-4 0x1.3365905a7f62ap-2 11 7 1"; do
  set -- $spec; lat=$1; X=$2; W=$3; L2=$4; i=$5; W2=$((W + 2)); D=$T/tab_${lat}_$i; mkdir -p $D
  run $NEW $LD/$lat.lat 0 1 1 0 --threads 1 --starts $i --lean --leansave $D --cert $W $X > $T/s_${lat}_$i.txt
  run $NEW $LD/$lat.lat 0 1 1 0 --threads 1 --starts $i --lean --dbtoo --lean2 $L2 --cert $W2 $X > $T/b_${lat}_$i.txt
  run $NEW $LD/$lat.lat 0 1 1 0 --threads 1 --starts $i --lean --dbtoo --lean2 $L2 --lean2load $D --cert $W2 $X > $T/c_${lat}_$i.txt
  cmp -s <(f $T/b_${lat}_$i.txt) <(f $T/c_${lat}_$i.txt) && r=identical || r=DIFFER
  echo "R2 $lat i=$i: span $W saved by --cert $W, used two-sided in --cert $W2: lean2load vs build $r ($(f $T/c_${lat}_$i.txt | wc -l) lines, $(grep -c '^# leanload' $T/c_${lat}_$i.txt) leanload)"
  # top span W2 saved too, then both flags at once
  run $NEW $LD/$lat.lat 0 1 1 0 --threads 1 --starts $i --lean --leansave $D --cert $W2 $X > /dev/null
  run $NEW $LD/$lat.lat 0 1 1 0 --threads 1 --starts $i --lean --dbtoo --lean2 $L2 --lean2load $D --leanload $D --cert $W2 $X > $T/d_${lat}_$i.txt
  cmp -s <(f $T/b_${lat}_$i.txt) <(f $T/d_${lat}_$i.txt) && r=identical || r=DIFFER
  echo "R2 $lat i=$i: --lean2load + --leanload vs build $r ($(grep -c '^# leanload' $T/d_${lat}_$i.txt) leanload)"
done
# R3 refusals (3.3.4.3.4, class 0, two-sided span 13 in a --cert 15 run)
lat=3-3-4-3-4; X=0x1.319ce0a25d9b7p-2
try() { run $NEW $LD/$lat.lat 0 1 1 0 --threads 1 --starts 0 --lean --lean2 9 --lean2load $1 --cert 15 $X > $T/r.txt; echo "rc=$? $(grep -E 'FATAL|^# leanload' $T/r.txt | head -2 | tr '\n' ' ')"; }
D=$T/r_class; mkdir -p $D; cp $T/tab_${lat}_1/lean_i1_W13.bin $D/lean_i0_W13.bin; echo "R3 class-1 file renamed to class 0: $(try $D)"
D=$T/r_span;  mkdir -p $D; cp $T/tab_${lat}_0/lean_i0_W15.bin $D/lean_i0_W13.bin; echo "R3 span-15 file renamed to span 13: $(try $D)"
D=$T/r_lat;   mkdir -p $D
run $NEW $LD/4-8-8.lat 0 1 1 0 --threads 1 --starts 0 --lean --leansave $D --cert 13 $X > $T/s488.txt
echo "R3 4.8.8 file (N=3 C=4, same height/offsets) into 3.3.4.3.4: $(try $D)"
# R4 header says not closed, checksum recomputed
D=$T/r_closed; mkdir -p $D; cp $T/tab_${lat}_0/lean_i0_W13.bin $D/
python3 - $D/lean_i0_W13.bin <<'PY'
import sys, struct
p = sys.argv[1]; b = bytearray(open(p, 'rb').read())
MAXC = 16   # bridges_per.c: #define MAXC 16; LHdr is 8-byte fields only
assert struct.unpack_from('<Q', b, 8 * (10 + MAXC + 1))[0] == 1 and struct.unpack_from('<Q', b, 8 * (10 + MAXC + 2))[0] == 0
struct.pack_into('<Q', b, 8 * (10 + MAXC + 1), 0)
def fnv(h, data):
    for c in data:
        h ^= c; h = (h * 1099511628211) & 0xffffffffffffffff
    return h
body = bytes(b[:-8]); struct.pack_into('<Q', b, len(b) - 8, fnv(14695981039346656037, body))
open(p, 'wb').write(b); print('MAXC', MAXC)
PY
echo "R4 closed=0 with a valid checksum: $(try $D)"
