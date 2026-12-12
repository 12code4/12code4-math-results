#!/usr/bin/env python3
"""Exact-rational bounds on W(hc,q) from hcq_cyl / hcq_upper2 output.
Line: q n iters hex(min) hex(max) hex(min v) E time.  Lambda_n <= hi/(1-u)^(E+1), >= lo/(1+u)^(E+1).
Upper W <= Lambda_n^(1/(2n)); lower W >= (Lambda_n/Lambda_{n-1})^(1/2).
"""
import sys
from fractions import Fraction as Fr
U = Fr(1, 2 ** 53)

def root(x, k, up, bits=70):
    lo, hi = Fr(1), Fr(16)
    for _ in range(bits):
        mid = (lo + hi) / 2
        if mid ** k < x or (not up and mid ** k == x): lo = mid
        else: hi = mid
    assert hi ** k >= x and lo ** k <= x
    return hi if up else lo

def dec(x, digits=13, up=True):
    v = x * 10 ** digits
    i = v.numerator // v.denominator
    if up and Fr(i) != v: i += 1
    s = str(i)
    return s[:-digits] + "." + s[-digits:]

d = {}
for line in open(sys.argv[1]):
    f = line.split()
    if not f: continue
    q, n, E = int(f[0]), int(f[1]), int(f[6])
    assert float.fromhex(f[5]) >= 2.0 ** -900
    d[n] = (Fr(float.fromhex(f[3])) / (1 + U) ** (E + 1), Fr(float.fromhex(f[4])) / (1 - U) ** (E + 1))
for n in sorted(d):
    s = f"q={q} L={2*n:>2}  W <= {dec(root(d[n][1], 2 * n, True))}"
    if n - 1 in d:
        s += f"   W >= {dec(root(d[n][0] / d[n - 1][1], 2, False), up=False)}"
    print(s)
