#!/usr/bin/env python3
"""Exact h(A, I) = min |B|, B subset I = [lo, lo+M-1], M = max A, with prod A | prod B.  Own code.

Only capped valuation vectors matter: c(b)_p = min(v_p(b), e_p), e = exponent vector of prod A.
h = min sum_t x_t  s.t.  sum_t c_t,p x_t >= e_p (all p),  0 <= x_t <= mult_t, x integer,
over the distinct nonzero capped vectors t.  Solved by scipy.optimize.milp (HiGHS, mip_rel_gap = 0).
The solution is turned into an actual set B of integers and prod B % prod A == 0 is checked on integers,
so h <= |B| is certified independently of the solver; the lower bound (optimality) is HiGHS's.
Works for huge lo (valuations from residues: positions divisible by p^k are found by (-lo) mod p^k)."""
from math import prod
from collections import defaultdict
import numpy as np
from scipy.optimize import milp, LinearConstraint, Bounds
from scipy.sparse import csr_matrix


def factor(n):
    f = {}
    d = 2
    while d * d <= n:
        while n % d == 0:
            f[d] = f.get(d, 0) + 1
            n //= d
        d += 1 if d == 2 else 2
    if n > 1:
        f[n] = f.get(n, 0) + 1
    return f


def demand(A):
    e = defaultdict(int)
    for a in A:
        for p, k in factor(a).items():
            e[p] += k
    return dict(sorted(e.items()))


def profiles(A, lo):
    M = max(A)
    e = demand(A)
    prof = defaultdict(dict)          # offset -> {p: capped valuation}
    for p, ep in e.items():
        q = p
        for k in range(1, ep + 1):
            off = (-lo) % q
            while off < M:
                prof[off][p] = k
                off += q
            q *= p
    return e, prof


def h_exact(A, lo, time_limit=60.0, verify=True):
    A = list(A)
    assert len(set(A)) == len(A) and min(A) >= 2
    M = max(A)
    e, prof = profiles(A, lo)
    primes = list(e)
    pidx = {p: i for i, p in enumerate(primes)}
    types = defaultdict(list)
    for off, c in prof.items():
        types[tuple(sorted(c.items()))].append(off)
    T = list(types.items())
    rows, cols, vals = [], [], []
    for j, (c, offs) in enumerate(T):
        for p, k in c:
            rows.append(pidx[p]); cols.append(j); vals.append(k)
    Amat = csr_matrix((vals, (rows, cols)), shape=(len(primes), len(T)))
    E = np.array([e[p] for p in primes], dtype=float)
    ub = np.array([len(offs) for c, offs in T], dtype=float)
    res = milp(c=np.ones(len(T)), constraints=[LinearConstraint(Amat, lb=E, ub=np.inf)],
               integrality=np.ones(len(T)), bounds=Bounds(np.zeros(len(T)), ub),
               options={'time_limit': time_limit, 'mip_rel_gap': 0.0})
    if res.x is None:
        raise RuntimeError(f"milp failed: {res.message}")
    x = np.round(res.x).astype(int)
    B = []
    for j, (c, offs) in enumerate(T):
        B.extend(lo + o for o in offs[:x[j]])
    h = len(B)
    optimal = (res.status == 0)
    if verify:
        assert prod(B) % prod(A) == 0, "cover check failed"
        assert all(lo <= b < lo + M for b in B) and len(set(B)) == len(B)
    return h, optimal, B, len(T), len(primes)


if __name__ == '__main__':
    # self-test against the Phase-1 witnesses (exact values known: 11, 12)
    A8 = [37 * 37, 37 * 41, 37 * 43, 37 * 47, 37 * 53, 41 * 53, 43 * 53, 47 * 53]
    print(h_exact(A8, 246043396342067361 + 1)[:2], "expected 11")
    A9 = [841, 899, 961, 1073, 1147, 1189, 1247, 1271, 1333]
    print(h_exact(A9, 155833862424258021 - 666)[:2], "expected 12")
