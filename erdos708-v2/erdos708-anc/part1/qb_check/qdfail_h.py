#!/usr/bin/env python3
"""Targeted exact-h test where the sufficient condition Q_d fails (n = 15..31, n^2 <= M < M1(n)):
A = M + all class-3 multiples d*c (c >= u) of the failing modulus d + class-3 elements whose modulus shares
the largest gcd with d, filled with further class-3 elements; many windows (random, CRT centres built from
the prime powers of d and of prod A, X = 0).  Own code.  Usage: python3 -I qdfail_h.py NWIN SEED"""
import sys, os, random
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from math import gcd, isqrt, prod
from hexact import h_exact, demand, factor
from c3_check import R0, admissible, slack
from e2e import cls

NWIN, seed = int(sys.argv[1]), int(sys.argv[2])
rng = random.Random(seed)
worst = None
tot = 0
for n in range(15, 32):
    R, _ = R0(n)
    fails = {}
    for M in range(n * n, R * R):
        for d, p, u in admissible(n, M):
            ok, s = slack(n, M, d, u)
            if not ok or s < 0:
                fails.setdefault(d, []).append(M)
    for d, Ms in sorted(fails.items()):
        for M in sorted({Ms[0], Ms[len(Ms) // 2], Ms[-1]}):
            def moddiv(a):
                return min(x for x in range(n + 1, a + 1) if a % x == 0)
            C3 = [a for a in range(2, M) if cls(a, n, M) == 3]
            core = [a for a in C3 if moddiv(a) == d]
            others = sorted([a for a in C3 if moddiv(a) != d], key=lambda a: (-gcd(moddiv(a), d), rng.random()))
            A = [M] + (core + others)[:n - 1]
            if len(A) < n:
                pool = [a for a in range(2, M) if a not in A]
                A = A + rng.sample(pool, n - len(A))
            A = sorted(A)
            assert len(A) == n and max(A) == M
            e = demand(A)
            los = [1] + [rng.randint(10 ** 6, 10 ** 15) for _ in range(NWIN)]
            for k in range(NWIN):
                N = 1
                for pp, ep in e.items():
                    if rng.random() < 0.6:
                        N *= pp ** rng.randint(1, ep)
                los.append(max(1, N - rng.randint(0, M - 1)))
            for k in range(NWIN):
                los.append(max(1, d * d * rng.randint(1, 10 ** 9) - rng.randint(0, M - 1)))
            hs = []
            for lo in los:
                h, opt, B, nt, npr = h_exact(A, lo)
                assert opt
                hs.append((h, lo))
                tot += 1
            mh = max(hs)
            print(f"n={n} d={d} M={M}: |core|={len(core)} max h={mh[0]} (2n={2*n}) over {len(los)} windows; A={A}", flush=True)
            if worst is None or mh[0] - 2 * n > worst[0]:
                worst = (mh[0] - 2 * n, n, d, M, mh[1])
print(f"total instances {tot}; worst h - 2n = {worst[0]} at n={worst[1]}, d={worst[2]}, M={worst[3]}, lo={worst[4]}")
