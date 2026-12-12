"""Randomised soundness test of the centered enclosure in cert_centered.py (round 2, Claude).

For a certificate file, draws random exact points B in the bracket box (vertices and interior points,
optionally with the box blown up by a factor F so that the enclosure is exercised at a visible scale),
computes the exact renewal A_W(B) and checks A^lo_W <= A_W(B) <= A^hi_W (W < Wmax) and
A^lo_Wmax <= A_Wmax(B) for B_Wmax in [B^lo, 2 B^lo], against both the centered and the naive enclosures.
Usage: python3 test_centered.py CERTFILE [NSAMPLES] [BLOWUP]
"""
import random
import sys
from fractions import Fraction as F

import cert_centered as cc

fn = sys.argv[1]
ns = int(sys.argv[2]) if len(sys.argv) > 2 else 20
blow = F(sys.argv[3]) if len(sys.argv) > 3 else F(1)
cert, low, xc, xhex, Wmax, cls, _ = cc.parse([fn])
n = len(cls)
Blo, Bhi = cc.boxes(cert, low, Wmax, cls, F(0))
# blow the box up around its midpoint (W < Wmax); the top span gets [B^lo, 2 B^lo]
for W in range(1, Wmax):
    for a in range(n):
        for b in range(n):
            m, r = (Blo[W][a][b] + Bhi[W][a][b]) / 2, (Bhi[W][a][b] - Blo[W][a][b]) / 2 * blow
            Blo[W][a][b], Bhi[W][a][b] = max(m - r, F(0)), m + r
for a in range(n):
    for b in range(n):
        Bhi[Wmax][a][b] = 2 * Blo[Wmax][a][b]
encl = {name: meth(Blo, Bhi, Wmax, n) for name, meth in (('centered', cc.centered), ('naive', cc.naive))}
rng = random.Random(1)
bad = {'centered': 0, 'naive': 0}
for s in range(ns):
    B = [[[None] * n for _ in range(n)] for _ in range(Wmax + 1)]
    for W in range(1, Wmax + 1):
        for a in range(n):
            for b in range(n):
                lo, hi = Blo[W][a][b], Bhi[W][a][b]
                t = rng.choice([F(0), F(1), F(rng.randrange(10 ** 6), 10 ** 6)])
                B[W][a][b] = lo + t * (hi - lo)
    A = [None] * (Wmax + 1)
    for W in range(1, Wmax + 1):
        X = [r[:] for r in B[W]]
        for W1 in range(1, W):
            P = cc.mul(A[W1], B[W - W1])
            X = [[X[a][b] - P[a][b] for b in range(n)] for a in range(n)]
        A[W] = X
    for name, (Alo, Ahi) in encl.items():
        for W in range(1, Wmax + 1):
            for a in range(n):
                for b in range(n):
                    if A[W][a][b] < Alo[W][a][b] or (W < Wmax and A[W][a][b] > Ahi[W][a][b]):
                        bad[name] += 1
print(f'{fn}: {ns} random points, box blow-up {blow}: enclosure violations centered={bad["centered"]} naive={bad["naive"]}')
sys.exit(1 if bad['centered'] or bad['naive'] else 0)
