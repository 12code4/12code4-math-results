#!/usr/bin/env python3
"""Compare rerun outputs with the run's recorded lines, every field except the per-point time (5th tab field).
usage: compare.py <label> <rerun_out.txt> [more ...]
Recorded lines come from the merged run dir (all *_o?.txt) for n >= 201, or from pilot050/n200/n200_out.txt for n <= 200.
For each rerun line: the recorded line with the same (n, M, mask) must exist and agree in fields 1-4 and 6+
(the FAILS field, if any, included).  Reports count, mismatches, missing keys, rerun time vs recorded time."""
import glob, sys
RUN = '/path/to/runs/pilot050/run050L'
N200 = '/path/to/runs/pilot050/n200/n200_out.txt'
rec = {}
for fn in sorted(glob.glob(RUN + '/n*_o?.txt')) + [N200]:
    for ln in open(fn):
        f = ln.rstrip('\n').split('\t'); rec[tuple(f[:3])] = f
label = sys.argv[1]; npts = mism = miss = 0; tr = tg = 0.0; ex = []
for fn in sys.argv[2:]:
    for ln in open(fn):
        f = ln.rstrip('\n').split('\t'); k = tuple(f[:3]); npts += 1
        if k not in rec: miss += 1; ex.append('missing ' + str(k)); continue
        g = rec[k]
        if f[:4] + f[5:] != g[:4] + g[5:]: mism += 1; ex.append('mismatch %s\n  rerun %s\n  run   %s' % (k, f, g)); continue
        tr += float(f[4]); tg += float(g[4])
print('%s: %d points, %d mismatches, %d missing; rerun time %.1f s, recorded time %.1f s' % (label, npts, mism, miss, tr, tg))
for x in ex[:10]: print(x)
