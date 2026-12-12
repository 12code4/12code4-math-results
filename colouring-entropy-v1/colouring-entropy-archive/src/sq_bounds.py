#!/usr/bin/env python3
"""Bounds on W(sq,q) from certified enclosures of Lambda_n (output of sq_diag).

Theorem (notes/method.md, square section): (Lambda_{n+1}/Lambda_n)^{1/2} <= W <= Lambda_n^{1/(2n)}
for the diagonal cylinders of circumference n.  Hex-float columns, mpmath intervals at 60 digits,
outward rounding when printed.
"""
import sys
from mpmath import iv, mp, mpf
sys.path.insert(0, __import__("os").path.dirname(__file__))
from hc3_bounds import fmt_down, fmt_up

iv.dps = 60
mp.dps = 60

d = {}
for line in open(sys.argv[1] if len(sys.argv) > 1 else "results/sqdiag/q4_bounds.txt"):
    p = line.split()
    if len(p) >= 8:
        d[int(p[1])] = (mpf(float.fromhex(p[5])), mpf(float.fromhex(p[6])))
best_up = best_lo = None
print(f"{'n':>3} {'upper':>16} {'lower':>16}")
for n in sorted(d):
    lo, hi = d[n]
    upv = mpf((iv.mpf(hi) ** (iv.mpf(1) / (2 * n))).b)
    line = f"{n:>3} {fmt_up(upv, 13)}"
    best_up = upv if best_up is None else min(best_up, upv)
    if n - 1 in d:
        lov = mpf(iv.sqrt(iv.mpf(lo) / iv.mpf(d[n - 1][1])).a)
        line += f"  {fmt_down(lov, 13)}"
        best_lo = lov if best_lo is None else max(best_lo, lov)
    print(line)
print(f"\nbest upper: W <= {fmt_up(best_up, 15)}")
