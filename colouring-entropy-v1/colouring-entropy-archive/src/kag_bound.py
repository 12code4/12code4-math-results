#!/usr/bin/env python3
"""Exact-rational bounds on W(kag,q) from kag_cyl / kag_upper2 output.

Line: q p iters hex(min ratio) hex(max ratio) hex(min v) [E] time.  rho_p = rho(T_0 T_1) on the
cylinder with 2p lines, one step of T_0 T_1 = two columns = 6p sites. With u = 2^-53 and E block
roundings (kag_cyl: E = 2p(q-1)^2; kag_upper2 prints E): rho_p <= hi/(1-u)^(E+1), rho_p >= lo/(1+u)^(E+1).
Upper: W <= rho_p^(1/(6p)).  Lower: W >= (rho_{p+1}/rho_p)^(1/6)  (method.md, kagome section).
"""
import sys
from fractions import Fraction as Fr

U = Fr(1, 2 ** 53)

def root(x, k, up, bits=70):
    lo, hi = Fr(1), Fr(16)
    for _ in range(bits):
        mid = (lo + hi) / 2
        if mid ** k < x or (not up and mid ** k == x):
            lo = mid
        else:
            hi = mid
    assert hi ** k >= x and lo ** k <= x
    return hi if up else lo

def dec(x, digits=13, up=True):
    v = x * 10 ** digits
    i = v.numerator // v.denominator
    if up and Fr(i) != v:
        i += 1
    s = str(i)
    return s[:-digits] + "." + s[-digits:]

d = {}
for line in open(sys.argv[1]):
    f = line.split()
    if not f: continue
    q, p = int(f[0]), int(f[1])
    assert float.fromhex(f[5]) >= 2.0 ** -900
    E = int(f[6]) if len(f) == 8 else 2 * p * (q - 1) ** 2
    lo = Fr(float.fromhex(f[3])) / (1 + U) ** (E + 1)
    hi = Fr(float.fromhex(f[4])) / (1 - U) ** (E + 1)
    d[p] = (lo, hi)
for p in sorted(d):
    s = f"q={q} lines={2*p:>2}  W <= {dec(root(d[p][1], 6 * p, True))}"
    if p - 1 in d:
        s += f"   W >= {dec(root(d[p][0] / d[p - 1][1], 6, False), up=False)}"
    print(s)
