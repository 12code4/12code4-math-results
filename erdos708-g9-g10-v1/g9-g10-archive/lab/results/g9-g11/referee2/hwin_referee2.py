"""Referee 2: exact h(A, I) on one window I = {x+1, ..., x+M} by 0/1 ILP (scipy HiGHS), with the optimal
cover re-checked by exact integer divisibility (prod A | prod C).  Input lines: 'x a_1 .. a_n'.
Prints x, set, h.  (The ILP optimum is trusted for the lower bound; this is a sanity check.)"""
import sys, math
import numpy as np
from scipy.optimize import milp, LinearConstraint, Bounds
from collections import Counter
def fac(x):
    f = Counter(); p = 2
    while p * p <= x:
        while x % p == 0: f[p] += 1; x //= p
        p += 1
    if x > 1: f[x] += 1
    return f
def vp(t, p):
    v = 0
    while t % p == 0: t //= p; v += 1
    return v
for line in sys.stdin:
    t = list(map(int, line.split()))
    if not t: continue
    x, A = t[0], t[1:]
    M = max(A); e = Counter()
    for a in A: e.update(fac(a))
    ps = sorted(e)
    W = list(range(x + 1, x + M + 1))
    V = np.array([[min(vp(w, p), e[p]) for w in W] for p in ps], dtype=float)
    keep = V.sum(axis=0) > 0
    Wk = [w for w, k in zip(W, keep) if k]; Vk = V[:, keep]
    res = milp(c=np.ones(len(Wk)), constraints=LinearConstraint(Vk, lb=[e[p] for p in ps], ub=np.inf),
               integrality=np.ones(len(Wk)), bounds=Bounds(0, 1))
    C = [w for w, y in zip(Wk, res.x) if y > 0.5]
    ok = math.prod(C) % math.prod(A) == 0
    print(x, *A, "h =", len(C), "cover_ok" if ok else "COVER_BAD", "status", res.status)
