#!/usr/bin/env bash
# Tests of the F4 hardening of --leanload/--lean2load (Claude, machine 3, 2026-11-27).  Run from the worktree root.
# Usage: test_leanf4.sh OLD_BINARY NEW_BINARY [TMPDIR]
ulimit -v 2000000; export OMP_NUM_THREADS=1
OLD=$1; NEW=$2; T=${3:-/tmp/t_f4}; rm -rf $T; mkdir -p $T/a $T/b $T/old $T/w
LD=problems/saw/src/lattices; L=$LD/3-3-4-3-4.lat; X=0x1.319ce0a25d9b7p-2
f() { grep -E "^(XC|CERT|LOW|DB) " "$1"; }
r() { nice -n 19 "$@"; }
# T1: without the IO flags, the output equals the previous binary's (all classes, --lean --lean2 8 --cert 12)
for i in 0 1 2 3; do
  r $OLD $L 0 1 1 0 --threads 1 --starts $i --lean --dbtoo --lean2 8 --cert 12 $X > $T/o$i.txt
  r $NEW $L 0 1 1 0 --threads 1 --starts $i --lean --dbtoo --lean2 8 --cert 12 $X > $T/n$i.txt
  cmp -s <(f $T/o$i.txt) <(f $T/n$i.txt) && echo "T1 class $i: identical ($(f $T/n$i.txt | wc -l) lines)" || echo "T1 class $i: DIFFER"
done
# T2: save a top span (W = 13), then use it as --leanload (--cert 13) and as --lean2load (--cert 15): identical to building
r $NEW $L 0 1 1 0 --threads 1 --starts 0 --lean --dbtoo --leansave $T/a --cert 13 $X > $T/s13.txt
r $NEW $L 0 1 1 0 --threads 1 --starts 0 --lean --dbtoo --leanload $T/a --cert 13 $X > $T/l13.txt
cmp -s <(f $T/s13.txt) <(f $T/l13.txt) && echo "T2a leanload = build ($(f $T/l13.txt | wc -l) lines; $(grep -c '^# leanload' $T/l13.txt) load)" || echo "T2a DIFFER"
r $NEW $L 0 1 1 0 --threads 1 --starts 0 --lean --dbtoo --lean2 8 --cert 15 $X > $T/b15.txt
r $NEW $L 0 1 1 0 --threads 1 --starts 0 --lean --dbtoo --lean2 8 --lean2load $T/a --cert 15 $X > $T/c15.txt
cmp -s <(f $T/b15.txt) <(f $T/c15.txt) && echo "T2b lean2load = build ($(f $T/c15.txt | wc -l) lines; $(grep -c '^# leanload' $T/c15.txt) load)" || echo "T2b DIFFER"
# T3: a table of another lattice file with the same N, C, height, sweep, offsets (4.8.8, period differs) is refused
r $NEW $LD/4-8-8.lat 0 1 1 0 --threads 1 --starts 0 --lean --leansave $T/b --cert 13 $X > /dev/null
r $NEW $L 0 1 1 0 --threads 1 --starts 0 --lean --leanload $T/b --cert 13 $X > $T/t3.txt 2>&1; echo "T3 4.8.8 table into 3.3.4.3.4: rc=$? $(tail -n 1 $T/t3.txt)"
# T4: the same geometry with different file bytes (a trailing newline added: equal P, equal strip) is refused by the hash
cp $L $T/w/3-3-4-3-4-copy.lat; echo >> $T/w/3-3-4-3-4-copy.lat
r $NEW $T/w/3-3-4-3-4-copy.lat 0 1 1 0 --threads 1 --starts 0 --lean --leanload $T/a --cert 13 $X > $T/t4.txt 2>&1; echo "T4 same geometry, other file bytes: rc=$? $(tail -n 1 $T/t4.txt)"
# T5: a table written by the previous binary (old magic, no lattice hash) is refused
r $OLD $L 0 1 1 0 --threads 1 --starts 0 --lean --leansave $T/old --cert 13 $X > /dev/null
r $NEW $L 0 1 1 0 --threads 1 --starts 0 --lean --leanload $T/old --cert 13 $X > $T/t5.txt 2>&1; echo "T5 pre-F4 table: rc=$? $(tail -n 1 $T/t5.txt)"
# T6: out-of-range target / class with a recomputed valid checksum is refused by the range check
for mode in target class; do
  mkdir -p $T/m_$mode; python3 - $T/a/lean_i0_W13.bin $T/m_$mode/lean_i0_W13.bin $mode <<'PY'
import struct, sys
src, dst, mode = sys.argv[1:]
b = bytearray(open(src, 'rb').read())
H = 8 * (1 + 9 + 16 + 6 + 1)             # LHdr: magic, 9 int64, off[16], 6 counters, lathash
P = struct.unpack_from('<q', b, 8 * 3)[0]
pos = H; found = None
for p in range(P):
    n, nm = struct.unpack_from('<QQ', b, pos); pos += 16 + n
    for k in range(nm):
        code = struct.unpack_from('<I', b, pos + 4 * k)[0]
        comp = code >> 31
        if found is None and ((mode == 'target' and not comp) or (mode == 'class' and comp)):
            found = pos + 4 * k
            code = (code & 0xe0000000) | 0x1ffffff0     # index far out of range
            struct.pack_into('<I', b, found, code)
    pos += 4 * nm
h = 14695981039346656037
for c in b[:pos]:
    h ^= c; h = (h * 1099511628211) & 0xffffffffffffffff
struct.pack_into('<Q', b, pos, h)
open(dst, 'wb').write(b)
PY
  r $NEW $L 0 1 1 0 --threads 1 --starts 0 --lean --leanload $T/m_$mode --cert 13 $X > $T/t6$mode.txt 2>&1; echo "T6 $mode out of range (valid checksum): rc=$? $(tail -n 1 $T/t6$mode.txt)"
done
