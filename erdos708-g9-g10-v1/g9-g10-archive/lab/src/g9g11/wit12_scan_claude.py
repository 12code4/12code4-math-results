"""Erdős #708 (2026-12-13): witness scan for g(12) >= 18 (cloud, J's go-ahead "Push now on g").
Base: S(2,3) = {29^2,31^2,37^2,29*31,29*37,31*37} u {29,31,37}x{41,43}, M = 1591, h = 17 on its hub window
(notes/large-n-lower-opus.md §1 recipe and §5 table).  Inside class S the hub window is optimal (Theorem S),
so an 18 needs an element with Omega >= 3.  Variants scanned (window kept at length 1591, the recipe's):
  swap: replace one base element a != 1591 by x (x < 1591, Omega(x) >= 3, x not in A).
Exact h on that one window by ILP (HiGHS); report every set with h >= 18 (one window suffices for a lower bound).
Usage: wit12_scan_claude.py K N  (process jobs with index = K mod N)."""
import sys, numpy as np
from math import prod
from scipy.optimize import milp, LinearConstraint, Bounds

def vp(x, p):
    c = 0
    while x % p == 0: x //= p; c += 1
    return c
def fac(x):
    f = {}; p = 2
    while p * p <= x:
        while x % p == 0: f[p] = f.get(p, 0) + 1; x //= p
        p += 1
    if x > 1: f[x] = f.get(x, 0) + 1
    return f
def crt(congs):
    x, m = 0, 1
    for a, n in congs:
        k = ((a - x) * pow(m, -1, n)) % n; x, m = x + m * k, m * n
    return x % m, m
L = [29, 31, 37]; HV = [41, 43]
A0 = sorted([q * q for q in L] + [L[i] * L[j] for i in range(3) for j in range(i + 1, 3)] + [q * p for q in L for p in HV])
M = max(A0); assert M == 1591 and len(A0) == 12
b0, mod = crt([(p * (p - 1) // 2, p * p) for p in HV] + [(q * q - q, q ** 3) for q in L])
lo = (M - 1) // 2; s = b0 - lo; t = s + M - 1
def h_of(A):
    e = {}
    for a in A:
        for p, k in fac(a).items(): e[p] = e.get(p, 0) + k
    P = sorted(e)
    els = sorted({y for p in P for y in range(s + (-s) % p, t + 1, p)})
    V = np.array([[min(vp(y, p), e[p]) for p in P] for y in els], dtype=float)
    r = milp(c=np.ones(len(els)), constraints=LinearConstraint(V.T, lb=[e[p] for p in P], ub=np.inf),
             integrality=np.ones(len(els)), bounds=Bounds(0, 1))
    assert r.status == 0
    h = int(round(r.fun)); B = [els[j] for j in range(len(els)) if r.x[j] > 0.5]
    assert prod(B) % prod(A) == 0 and len(B) == h
    return h
K, N = int(sys.argv[1]), int(sys.argv[2])
if K == 0: print("# base h =", h_of(A0), flush=True)
xs = [x for x in range(2, M) if x not in A0 and sum(fac(x).values()) >= 3]
jobs = [(a, x) for a in A0 if a != M for x in xs]
best = 0; hist = {}
for i, (a, x) in enumerate(jobs):
    if i % N != K: continue
    A = [y for y in A0 if y != a] + [x]
    h = h_of(A); best = max(best, h); hist[h] = hist.get(h, 0) + 1
    if h >= 18: print("WITNESS drop=%d add=%d h=%d" % (a, x, h), flush=True)
print("# part %d/%d: %d jobs, max h %d, histogram %s" % (K, N, len(jobs[K::N]), best, dict(sorted(hist.items()))), flush=True)
