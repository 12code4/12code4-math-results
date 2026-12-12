import os
"""Audit 2026-12-08: exact check of the Proposition-cert certificates (d = 2..12) and of the
table columns.  Own code.  Condition (eq:cert): x F_{P,r}(W,q) <= B q^{1+2P+r} for all
P, r >= 0, P + r <= d-1, W = B q^{2d-2}, F = sum_j [z^j] (1+qz)(1+2z+qz^2)^P (1+z)^r W^j q^{-C(j,2)}.
"""
import json, sys
from fractions import Fraction as Fr
from mpmath import mp, mpf, e as E_
mp.dps = 40
C = json.load(open(os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'results', 'certs-d2-12.json')))

def polymul(a, b):
    c = [Fr(0)] * (len(a) + len(b) - 1)
    for i, x in enumerate(a):
        for j, y in enumerate(b):
            c[i + j] += x * y
    return c

def Gcoef(P, r, q):
    g = [Fr(1), q]
    for _ in range(P): g = polymul(g, [Fr(1), Fr(2), q])
    for _ in range(r): g = polymul(g, [Fr(1), Fr(1)])
    return g

paper_table = {2: (4.701913, 2.9190), 3: (9.425876, 2.8056), 4: (14.504795, 2.6882), 5: (19.735434, 2.6027),
               6: (25.040113, 2.5410), 7: (30.385563, 2.4952), 8: (35.755615, 2.4601), 9: (41.141573, 2.4325),
               10: (46.538382, 2.4103), 11: (51.942908, 2.3921), 12: (57.353113, 2.3768)}
bs = {}
allok = True
for c in C:
    d = c['d']; q = Fr(c['q']); B = Fr(c['B']); x = Fr(c['x'])
    W = B * q ** (2 * d - 2)
    worst = Fr(0); worstPr = None
    ok = q >= 1 and B > 0 and x > 0
    for P in range(d):
        for r in range(d - P):
            g = Gcoef(P, r, q)
            F = sum(gj * W ** j / q ** (j * (j - 1) // 2) for j, gj in enumerate(g))
            lhs = x * F; rhs = B * q ** (1 + 2 * P + r)
            ratio = lhs / rhs
            if ratio > worst: worst, worstPr = ratio, (P, r)
            if lhs > rhs: ok = False
    inv = 1 / x
    dec = Fr(c['bound_1_over_x'])
    tab, Ktab = paper_table[d]
    Lam = mpf(tab)
    K = 2 * d * (Lam - (2 * d - 3) * E_) / E_
    bsv = (2 * d - 2) * E_ + mpf(1) / (2 * d - 2)
    K_ok = K <= Ktab and Ktab - K < mpf('0.0001')
    allok &= ok and dec >= inv and Fr(str(tab)) == dec and K_ok
    print(f"d={d:2d} cond {'OK ' if ok else 'FAIL'} worst ratio {float(worst):.12f} at (P,r)={worstPr}  "
          f"1/x={float(inv):.9f} decimal {float(dec)} >=1/x:{dec >= inv} table={tab} "
          f"K={mp.nstr(K, 8)} (table {Ktab}, rounded up ok: {K_ok})  B-S formula {mp.nstr(bsv, 8)}")
print("ALL", "PASS" if allok else "FAIL")
