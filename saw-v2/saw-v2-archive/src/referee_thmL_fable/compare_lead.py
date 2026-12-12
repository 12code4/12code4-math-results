#!/usr/bin/env python3
"""Compare my class polynomials (loops.py) with the lead's hd_lower_loops.loop_poly, n <= N, at d = 3..40 exact."""
import sys, json
sys.path.insert(0, sys.argv[2])
from hd_lower_loops import loop_poly, CLASSES, peval
P = json.load(open(sys.argv[1])); N = int(sys.argv[3])
def ev(key, d): return sum(c * d**i for i, c in enumerate(P.get(key, [0])))
def mine(c, n, d):
    S = lambda k: ev('S|%d|%s' % (n, k), d); T = lambda k: ev('T|%d|%s' % (n, k), d)
    St = S('s0+1') + S('s0-1') + S('g'); Tt = T('s0+1') + T('s0-1') + T('s1+1') + T('s1-1') + T('g')
    if c == 'SS': return St - S('s0-1')
    if c == 'ST': q, r = divmod(S('g'), 2 * (d - 1)); assert r == 0; return St - q
    if c == 'TS': return Tt - T('s0-1')
    if c == 'TT1': return Tt - T('s1-1')
    if c == 'TT2': return Tt - T('s1+1')
    if c == 'TT3': q, r = divmod(T('g'), 2 * (d - 2)); assert r == 0; return Tt - q
ok = True
for n in range(4, N + 1, 2):
    pl = loop_poly(n, 0, [], None)
    for d in range(3, 41):
        ok &= peval(pl, d) == ev('N|%d|g' % n, d)
    for c in CLASSES:
        p = loop_poly(n, *CLASSES[c])
        for d in range(3, 41):
            if peval(p, d) != mine(c, n, d): ok = False; print('DIFF', c, n, d)
    print('n =', n, 'compared', flush=True)
print('IDENTICAL at d = 3..40 for all classes and L_n, n <= %d' % N if ok else 'DIFFERENCES FOUND')
