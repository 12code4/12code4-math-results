#!/usr/bin/env python3
"""Exact-rational bounds on W(sq,q) from sq_upper2 output (independent of sq_bounds.py / mpmath).

Each line: q n iters hex(min ratio) hex(max ratio) time.  With u = 2^-53 and the error bound in
sq_upper2.c:  Lambda_n <= hi / (1-u)^(nq+1),  Lambda_n >= lo / (1+u)^(nq+1).
Upper: W <= Lambda_n^(1/(2n)).  Lower: W >= (Lambda_n / Lambda_{n-1})^(1/2).
"""
import sys
from fractions import Fraction as Fr

U = Fr(1, 2 ** 53)

def root(x, k, up, bits=70):
    lo, hi = Fr(1), Fr(8)
    for _ in range(bits):
        mid = (lo + hi) / 2
        if mid ** k < x or (not up and mid ** k == x):
            lo = mid
        else:
            hi = mid
    r = hi if up else lo
    assert (r ** k >= x) if up else (r ** k <= x)
    return r

def dec(x, digits=13, up=True):
    v = x * 10 ** digits
    i = v.numerator // v.denominator
    if up and Fr(i) != v:
        i += 1
    s = str(i)
    return s[:-digits] + "." + s[-digits:]

d = {}
for line in open(sys.argv[1]):
    p = line.split()
    q, n = int(p[0]), int(p[1])
    e = n * q + 1
    d[q, n] = (Fr(float.fromhex(p[3])) / (1 + U) ** e, Fr(float.fromhex(p[4])) / (1 - U) ** e)
for (q, n) in sorted(d):
    s = f"q={q} n={n:>2}  W <= {dec(root(d[q, n][1], 2 * n, True))}"
    if (q, n - 1) in d:
        s += f"   W >= {dec(root(d[q, n][0] / d[q, n - 1][1], 2, False), up=False)}"
    print(s)
