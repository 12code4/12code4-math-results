#!/usr/bin/env python3
"""Compare cert.c and cert2 output files line by line (every field except the time column) and summarise.
usage: cert2_cmp.py listfile cert_out cert2_out   (list: 'n M mask' lines; outputs in any order)
Prints: points, keys equal to the list, exact-line mismatches, X totals, points with X > 0, time ratio."""
import sys
def load(p):
    d = {}
    for line in open(p):
        f = line.rstrip('\n').split('\t')
        key = (int(f[0]), int(f[1]), int(f[2]))
        assert key not in d, ('duplicate', key, p)
        d[key] = (f[3], float(f[4]), f[5:] )
    return d
lst = [tuple(map(int, l.split()[:3])) for l in open(sys.argv[1]) if l.strip()]
a, b = load(sys.argv[2]), load(sys.argv[3])
keys = set(lst)
print(f"list points {len(lst)} distinct {len(keys)}; cert.c keys == list: {set(a) == keys}; cert2 keys == list: {set(b) == keys}")
mism = [k for k in sorted(keys) if k in a and k in b and (a[k][0], a[k][2]) != (b[k][0], b[k][2])]
def fld(s, name):
    for t in s.split():
        if t.startswith(name + '='): return int(t.split('=')[1])
xa = sum(fld(a[k][0], 'X') for k in keys if k in a); xb = sum(fld(b[k][0], 'X') for k in keys if k in b)
pxa = sum(1 for k in keys if k in a and fld(a[k][0], 'X') > 0); pxb = sum(1 for k in keys if k in b and fld(b[k][0], 'X') > 0)
ta = sum(a[k][1] for k in keys if k in a); tb = sum(b[k][1] for k in keys if k in b)
print(f"exact mismatches (all fields but time: G small big Etot S F C X nodes hash, FAILS): {len(mism)}")
for k in mism[:10]: print('  MISMATCH', k, '\n    cert.c', a[k][0], a[k][2], '\n    cert2 ', b[k][0], b[k][2])
print(f"X total cert.c {xa} cert2 {xb}; points with X>0 cert.c {pxa} cert2 {pxb}")
print(f"time cert.c {ta:.1f} s, cert2 {tb:.1f} s, ratio {ta / max(tb, 1e-9):.1f}")
ns = [k[0] for k in keys]; print(f"n range {min(ns)}..{max(ns)}, distinct n {len(set(ns))}")
