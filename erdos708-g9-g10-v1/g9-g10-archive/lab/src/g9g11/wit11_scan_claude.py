"""Erdős #708 (2026-12-13): witness scan for g(11) >= 16.  Base: K_{2,5} (light 59..73, heavy 79, 83;
M = 6059) on its hub window (notes/large-n-lower-opus.md §1 recipe, as in referee/lower_witness.py).
Add one x <= M with Omega(x) >= 3 (inside 𝒮 nothing beats 15: classmax11_claude.py), compute the exact
h on that one window by ILP (HiGHS), and report every x with h >= 16 (a lower-bound witness needs one window).
Usage: wit11_scan_claude.py K N  (process x with index = K mod N)."""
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
L10 = [59, 61, 67, 71, 73]; HV = [79, 83]
A10 = [q * p for q in L10 for p in HV]; M = max(A10)
b0, mod = crt([(p * (p - 1) // 2, p * p) for p in HV] + [(q * q - q, q ** 3) for q in L10])
lo = (M - 1) // 2; s = b0 - lo; t = s + M - 1
K, N = int(sys.argv[1]), int(sys.argv[2])
xs = [x for x in range(2, M) if x not in A10 and sum(fac(x).values()) >= 3]
best = 0
for i, x in enumerate(xs):
    if i % N != K: continue
    A = A10 + [x]
    e = {}
    for a in A:
        for p, k in fac(a).items(): e[p] = e.get(p, 0) + k
    P = sorted(e)
    els = sorted({y for p in P for y in range(s + (-s) % p, t + 1, p)})
    V = np.array([[min(vp(y, p), e[p]) for p in P] for y in els], dtype=float)
    r = milp(c=np.ones(len(els)), constraints=LinearConstraint(V.T, lb=[e[p] for p in P], ub=np.inf),
             integrality=np.ones(len(els)), bounds=Bounds(0, 1))
    assert r.status == 0
    h = int(round(r.fun))
    B = [els[j] for j in range(len(els)) if r.x[j] > 0.5]
    assert prod(B) % prod(A) == 0 and len(B) == h
    best = max(best, h)
    if h >= 16:
        print("WITNESS x=%d h=%d" % (x, h), flush=True)
print("# part %d/%d: %d x scanned, max h %d" % (K, N, len(xs[K::N]), best), flush=True)
