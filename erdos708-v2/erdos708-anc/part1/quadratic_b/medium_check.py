"""Checks of the medium-task lemmas (Lemma P2, Lemma P3 of the note), exact.

For Y = M/n and all x < y (< z) in (Y/2, Y]:
  P2: lcm(x,y) > 3Y/2.
  P3: T := M/x + M/y + M/z - M/lcm(x,y) - M/lcm(x,z) - M/lcm(y,z) >= (9/4) n.
Also, for sampled windows (aligned on lcm's and random), the true union
|C_x u C_y u C_z| > T - 6 and >= 2n when n >= 20; pairs: |C_x u C_y| >= 2n - ceil(2n/3).
Prints least margins.
"""
import sys, random
from fractions import Fraction as F
from math import gcd

def lcm(a, b): return a * b // gcd(a, b)

def cnt(m, X, M):  # multiples of m in [X+1, X+M]
    return (X + M) // m - X // m

def union3(x, y, z, X, M):
    a = cnt(x, X, M) + cnt(y, X, M) + cnt(z, X, M)
    b = cnt(lcm(x, y), X, M) + cnt(lcm(x, z), X, M) + cnt(lcm(y, z), X, M)
    c = cnt(lcm(lcm(x, y), z), X, M)
    return a - b + c

def union2(x, y, X, M):
    return cnt(x, X, M) + cnt(y, X, M) - cnt(lcm(x, y), X, M)

rng = random.Random(7)
minP3 = None; minU3 = None; minU2 = None; minT6 = None
for n in range(9, int(sys.argv[1]) + 1):
    for M in sorted({n * n, n * n + n // 2, n * n + n, (n + 3) ** 2, 2 * n * n, 3 * n * n, 4 * n * n}):
        Y = F(M, n)
        vals = [v for v in range(1, int(Y) + 1) if 2 * v > Y]
        for i, x in enumerate(vals):
            for j in range(i + 1, len(vals)):
                y = vals[j]
                assert 2 * lcm(x, y) > 3 * Y, (n, M, x, y)
                for X in (rng.randint(0, 10 ** 9), lcm(x, y) - 1 - M // 2, lcm(x, y) - 1):
                    if X < 0: continue
                    u = union2(x, y, X, M) - (2 * n - (-(-2 * n // 3)))
                    if minU2 is None or u < minU2[0]:
                        minU2 = (u, n, M, x, y, X)
                for k in range(j + 1, len(vals)):
                    z = vals[k]
                    T = F(M, x) + F(M, y) + F(M, z) - F(M, lcm(x, y)) - F(M, lcm(x, z)) - F(M, lcm(y, z))
                    r = T / n
                    if minP3 is None or r < minP3[0]:
                        minP3 = (r, n, M, x, y, z)
                    if rng.random() < 0.05:
                        L = lcm(lcm(x, y), z)
                        for X in (rng.randint(0, 10 ** 9), L - 1 - M // 2, L - 1, L - M):
                            if X < 0: continue
                            U = union3(x, y, z, X, M)
                            d6 = U - (T - 6)
                            if minT6 is None or d6 < minT6[0]:
                                minT6 = (d6, n, M, x, y, z, X)
                            if n >= 20:
                                d = U - 2 * n
                                if minU3 is None or d < minU3[0]:
                                    minU3 = (d, n, M, x, y, z, X)
print('P3 least T/n:', float(minP3[0]), minP3[1:])
print('least |union3| - (T-6):', float(minT6[0]), minT6[1:])
print('least |union3| - 2n (n>=20, sampled windows):', minU3)
print('least |union2| - (2n - ceil(2n/3)) (sampled windows):', minU2)
