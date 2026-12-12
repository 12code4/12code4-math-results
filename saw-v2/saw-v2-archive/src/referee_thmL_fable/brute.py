#!/usr/bin/env python3
"""Brute-force check of loops.py: direct DFS in Z^d (referee, Fable)."""
import sys, json
from loops import peval
from fractions import Fraction

def brute(d, n, taboo):
    """dict last step (axis,sign) -> # NBW closed n-step walks at 0 avoiding taboo."""
    steps = [(a, s) for a in range(d) for s in (1, -1)]
    res = {}
    pos = [0] * d
    def rec(k, last):
        if k == n:
            if not any(pos):
                res[last] = res.get(last, 0) + 1
            return
        if sum(abs(v) for v in pos) > n - k:
            return
        for (a, s) in steps:
            if last is not None and last[0] == a and last[1] == -s:
                continue
            pos[a] += s
            if tuple(pos) not in taboo:
                rec(k + 1, (a, s))
            pos[a] -= s
    rec(0, None)
    return res

polys = json.load(open(sys.argv[1]))
ok = True
for d, nmax in [tuple(map(int, s.split(":"))) for s in (sys.argv[2] if len(sys.argv) > 2 else "2:12,3:10,4:8,5:8").split(",")]:
    for kind in 'STN':
        if kind == 'S': ns = 1; taboo = {tuple([-1] + [0]*(d-1)), tuple([-2] + [0]*(d-1))}
        if kind == 'T': ns = 2; taboo = {tuple([-1] + [0]*(d-1)), tuple([-1, -1] + [0]*(d-2))}
        if kind == 'N': ns = 0; taboo = set()
        for n in range(4, nmax + 1, 2):
            b = brute(d, n, taboo)
            got = {}
            for (a, s), c in b.items():
                k = ('s%d%+d' % (a, s)) if a < ns else 'g'
                got[k] = got.get(k, 0) + c
            keys = [k.split('|')[2] for k in polys if k.startswith('%s|%d|' % (kind, n))]
            for k in set(keys) | set(got):
                p = polys.get('%s|%d|%s' % (kind, n, k), [0])
                v = peval([Fraction(x) for x in p], d)
                if v != got.get(k, 0):
                    ok = False; print('MISMATCH', d, kind, n, k, v, got.get(k, 0))
    print('d =', d, 'n <=', nmax, 'checked', flush=True)
print('ALL OK' if ok else 'FAILED')
