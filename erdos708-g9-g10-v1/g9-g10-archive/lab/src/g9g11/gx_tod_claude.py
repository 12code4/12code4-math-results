"""Erdős #708 (2026-12-13): convert sets 'a_1 .. a_n' to demand lines 'D M p1 e1 ..' for g7f_window2."""
import sys
from collections import Counter
def fac(x):
    f = Counter(); p = 2
    while p * p <= x:
        while x % p == 0: f[p] += 1; x //= p
        p += 1
    if x > 1: f[x] += 1
    return f
for line in sys.stdin:
    A = list(map(int, line.split()))
    if not A: continue
    e = Counter()
    for a in A: e.update(fac(a))
    print("D", max(A), *[x for p in sorted(e) for x in (p, e[p])], "#", *A)
