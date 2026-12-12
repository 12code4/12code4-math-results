#!/usr/bin/env python3
"""Referee compare: cert.c vs cert2 output lines, every tab field except field 5 (time) must be byte-identical.
usage: cmp.py list tags_or_- certfiles... -- cert2files...   prints per-tag counts and mismatches."""
import sys, collections
a = sys.argv[1:]; i = a.index('--')
lst, tags, fa, fb = a[0], a[1], a[2:i], a[i + 1:]
def load(fs):
    d = {}
    for p in fs:
        for line in open(p):
            f = line.rstrip('\n').split('\t'); k = tuple(map(int, f[:3]))
            assert k not in d, k
            d[k] = (f[:4] + f[5:], float(f[4]))
    return d
A, B = load(fa), load(fb)
keys = [tuple(map(int, l.split())) for l in open(lst) if l.strip()]
tg = {}
if tags != '-':
    for l in open(tags):
        k, t = l.rstrip('\n').split('\t'); tg[tuple(map(int, k.split()))] = t
per = collections.defaultdict(lambda: [0, 0, 0, 0.0, 0.0, 0])
bad = []
for k in keys:
    t = tg.get(k, 'all'); r = per[t]
    if k not in A or k not in B: r[2] += 1; continue
    r[0] += 1
    if A[k][0] != B[k][0]: r[1] += 1; bad.append(k)
    r[3] += A[k][1]; r[4] += B[k][1]
    if 'X=0 ' not in A[k][0][3]: r[5] += 1
for t in sorted(per): r = per[t]; print(f"{t:8s} compared {r[0]:4d} mismatches {r[1]} missing {r[2]} X>0 points {r[5]} time cert.c {r[3]:.1f}s cert2 {r[4]:.1f}s")
tot = [sum(per[t][j] for t in per) for j in range(6)]
print(f"TOTAL    compared {tot[0]} mismatches {tot[1]} missing {tot[2]} X>0 points {tot[5]} time cert.c {tot[3]:.1f}s cert2 {tot[4]:.1f}s")
for k in bad[:10]: print('MISMATCH', k, A[k][0], B[k][0])
