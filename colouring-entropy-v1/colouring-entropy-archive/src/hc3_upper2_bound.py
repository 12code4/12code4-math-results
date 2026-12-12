#!/usr/bin/env python3
"""Exact-rational bounds on W(hc,3) from hc3_upper2 output (independent of hc3_bounds.py / mpmath).

Each line: n L iters hex(min ratio) hex(max ratio) time.  With u = 2^-53 and the error bound in
hc3_upper2.c:  Lambda_L <= hi / (1-u)^(2n+1),  Lambda_L >= lo / (1+u)^(2n+1).
Upper:  W <= Lambda_L^(1/L).   Lower:  W >= (Lambda_L / Lambda_{L-2})^(1/2).
Roots are taken by exact bisection on rationals (upper rounded up, lower down).
"""
import sys
from fractions import Fraction as Fr

U = Fr(1, 2 ** 53)

def root_up(x, k, bits=64):
    lo, hi = Fr(1), Fr(4)
    for _ in range(bits):
        mid = (lo + hi) / 2
        lo, hi = (mid, hi) if mid ** k < x else (lo, mid)
    assert hi ** k >= x
    return hi

def root_down(x, k, bits=64):
    lo, hi = Fr(1), Fr(4)
    for _ in range(bits):
        mid = (lo + hi) / 2
        lo, hi = (mid, hi) if mid ** k <= x else (lo, mid)
    assert lo ** k <= x
    return lo

def dec(x, digits=13, up=True):
    q = 10 ** digits
    v = x * q
    i = v.numerator // v.denominator
    if up and Fr(i) != v:
        i += 1
    s = str(i)
    return s[:-digits] + "." + s[-digits:]

d = {}
for line in open(sys.argv[1]):
    p = line.split()
    n = int(p[0])
    lo = Fr(float.fromhex(p[3])) / (1 + U) ** (2 * n + 1)
    hi = Fr(float.fromhex(p[4])) / (1 - U) ** (2 * n + 1)
    d[n] = (lo, hi)
for n in sorted(d):
    up = root_up(d[n][1], 2 * n)
    s = f"L={2*n:>2}  W <= {dec(up)}"
    if n - 1 in d:
        s += f"   W >= {dec(root_down(d[n][0] / d[n - 1][1], 2), up=False)}"
    print(s)
