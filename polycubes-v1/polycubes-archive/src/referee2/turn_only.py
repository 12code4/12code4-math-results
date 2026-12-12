"""Referee 2 sanity probe (heuristic, floats): growth rate of the grammar with the TURN rule only
(no sibling rule). Two non-root types: straight child (|S| = 2d-1) and turned child (|S| = 2d-2).
  A = x(1+A)(1+B)^(2d-2),  B = x(1+A)(1+B)^(2d-3)
The growth rate is 1/x_c, x_c the largest x at which the monotone iteration from 0 converges."""
import sys
def converges(x, d, it=20000):
    A = B = 0.0
    for _ in range(it):
        if B > 1.0: return False
        A2 = x * (1 + A) * (1 + B) ** (2 * d - 2); B2 = x * (1 + A) * (1 + B) ** (2 * d - 3)
        if A2 > 1e6: return False
        if abs(A2 - A) + abs(B2 - B) < 1e-15: return True
        A, B = A2, B2
    return True
from math import e
for d in [5, 10, 20, 50, 100, 200]:
    lo, hi = 0.0, 1.0 / (2 * d)
    for _ in range(60):
        mid = (lo + hi) / 2
        lo, hi = (mid, hi) if converges(mid, d) else (lo, mid)
    rate = 1 / lo
    print(f"d={d:3d}: turn-only rate = {rate:.5f};  (rate - 2de)/e = {(rate - 2*d*e)/e:+.4f}")
