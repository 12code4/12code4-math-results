# Own recomputation of S27 §6's LOC tail at c = 3/5 (exact rationals), parameter search over r, K.
# For n >= N: (a) phi(n) = K^2 t0^2 - (2n-1)(K t0 + K(K-1) + 2 t0 q (r-1)) >= 0, t0 = cn/2 - 1, q = floor(K^2/4);
#             (b) 2c n^2 >= (n + D_t + 3/2)^2, D_t = 1 + B1(K-1) + C(B2(K-1)+1, 2), r^B1 > 2/c, r^B2 > 1/c.
# Both are quadratics in n; N = least integer >= every real root (leading coefficients > 0).
import sys
from fractions import Fraction as F
from math import isqrt
c = F(sys.argv[1]) if len(sys.argv) > 1 else F(3, 5)
def least_B(r, x):
    B = 0; p = F(1)
    while not p > x: p *= r; B += 1
    return B
def quad_N(a, b, cc):
    """least integer N with a n^2 + b n + cc >= 0 for all n >= N (a > 0)"""
    disc = b * b - 4 * a * cc
    if disc < 0: return 0
    # root upper bound
    N = int((-b) / (2 * a)) + 1
    lo, hi = max(N, 0), max(N, 0) + 1
    while a * hi * hi + b * hi + cc < 0: hi *= 2
    while lo < hi:
        m = (lo + hi) // 2
        if a * m * m + b * m + cc >= 0 and m >= -b / (2 * a): hi = m
        else: lo = m + 1
    return lo
best = None
for j in range(1, 60):
    r = 1 + F(j, 200)
    B1 = least_B(r, 2 / c); B2 = least_B(r, 1 / c)
    for K in range(2, 60):
        q = K * K // 4
        # phi with t0 = c n/2 - 1: expand
        # t0 = a1 n + a0
        a1, a0 = c / 2, F(-1)
        # K^2 t0^2
        A2 = K * K * a1 * a1; A1 = 2 * K * K * a1 * a0; A0 = K * K * a0 * a0
        # (2n - 1)(K t0 + K(K-1) + 2 t0 q (r-1)) = (2n-1)(g1 n + g0)
        g1 = K * a1 + 2 * q * (r - 1) * a1; g0 = K * a0 + K * (K - 1) + 2 * q * (r - 1) * a0
        P2 = A2 - 2 * g1; P1 = A1 - (2 * g0 - g1); P0 = A0 + g0
        if P2 <= 0: continue
        Na = quad_N(P2, P1, P0)
        m = B2 * (K - 1) + 1
        Dt = 1 + B1 * (K - 1) + m * (m - 1) // 2
        s = Dt + F(3, 2)
        # 2c n^2 - (n + s)^2 = (2c - 1) n^2 - 2 s n - s^2
        if 2 * c - 1 <= 0: continue
        Nb = quad_N(2 * c - 1, -2 * s, -s * s)
        N = max(Na, Nb)
        if best is None or N < best[0]: best = (N, r, K, B1, B2, Dt, Na, Nb)
print('c = %s: least tail N_t = %d at r = %s, K = %d, B1 = %d, B2 = %d, D_t = %d (phi from %d, D-cond from %d)' % ((c,) + best))
