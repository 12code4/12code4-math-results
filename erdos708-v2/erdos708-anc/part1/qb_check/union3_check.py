#!/usr/bin/env python3
"""Exhaustive check of the conclusion of Lemma 4.5'/4.6 for small n: for every M in the given list, every triple of
medium values Y/2 < x < y < z <= Y (Y = M/n) and EVERY window start X (X mod lcm(x,y,z) suffices, since every
count N_m(X) = floor((X+M)/m) - floor(X/m) with m | lcm(x,y,z) is periodic in X with that period),
min over X of |C_x u C_y u C_z| (inclusion-exclusion, exact integers, numpy int64), compared with 2n.
Usage: python3 -I union3_check.py NLO NHI EXTRA   (M in [n^2, n^2 + EXTRA] and {5n^2/4, 3n^2/2, 2n^2})"""
import sys
import numpy as np
from math import gcd


def lcm(a, b):
    return a * b // gcd(a, b)


lo, hi, extra = int(sys.argv[1]), int(sys.argv[2]), int(sys.argv[3])
for n in range(lo, hi + 1):
    Ms = sorted(set(range(n * n, n * n + extra + 1)) | {5 * n * n // 4, 3 * n * n // 2, 2 * n * n})
    worst = None
    ntr = 0
    for M in Ms:
        xs = [v for v in range(1, M // n + 1) if 2 * v * n > M]
        for i, x in enumerate(xs):
            for j in range(i + 1, len(xs)):
                y = xs[j]
                for z in xs[j + 1:]:
                    L = lcm(lcm(x, y), z)
                    X = np.arange(L, dtype=np.int64)
                    def N(m):
                        return (X + M) // m - X // m
                    u = N(x) + N(y) + N(z) - N(lcm(x, y)) - N(lcm(x, z)) - N(lcm(y, z)) + N(L)
                    mu = int(u.min())
                    ntr += 1
                    if worst is None or mu < worst[0]:
                        worst = (mu, M, x, y, z, int(u.argmin()))
    print(f"n={n}: {len(Ms)} values of M, {ntr} triples, all window starts: min |union of 3| = {worst[0]} "
          f"(2n = {2*n}, margin {worst[0] - 2*n}) at M={worst[1]}, (x,y,z)=({worst[2]},{worst[3]},{worst[4]}), X mod lcm={worst[5]}",
          flush=True)
