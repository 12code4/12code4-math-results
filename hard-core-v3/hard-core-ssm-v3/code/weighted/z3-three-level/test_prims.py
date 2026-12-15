#!/usr/bin/env python3
"""Unit test of w3check's rigorous primitives against mpmath (80 digits):
   tangent_ub(A,p,nu) >= max(0, sup_{u in (0,L]} t(u)(A + p V(u)) - nu u),
   H_ub(r) >= H(r) = max_{v in [0,L]} sqrt(1-e^-v) - r v,
   Gam_ub(c) >= Gam(c) = sup_{U>=0} g(U)(U+c).
usage: test_prims.py W3CHECK P Q"""
import sys, random, subprocess, mpmath as mp
mp.mp.dps = 80
exe, P, Q = sys.argv[1], int(sys.argv[2]), int(sys.argv[3])
lam = mp.mpf(P) / Q; L = mp.log(1 + lam)

def Vof(u): return mp.log(lam / mp.expm1(u))
def psi(u, A, p, nu): return -mp.expm1(-u) * (A + p * Vof(u)) - nu * u
def dpsi(u, A, p, nu): return mp.exp(-u) * (A + p * Vof(u)) - p - nu   # decreasing in u
def tang_true(A, p, nu):
    A, p, nu = mp.mpf(A), mp.mpf(p), mp.mpf(nu)
    if p == 0 and A <= nu: return mp.mpf(0)
    if dpsi(L, A, p, nu) >= 0: return max(mp.mpf(0), psi(L, A, p, nu))
    lo, hi = mp.mpf(10) ** -300, L        # dpsi(lo) > 0 (p > 0: +inf; p = 0: ~A - nu > 0)
    if dpsi(lo, A, p, nu) <= 0: return mp.mpf(0)   # max at the left end, psi(0+) = 0
    for _ in range(400):
        m = (lo + hi) / 2 if hi / lo < 4 else mp.sqrt(lo * hi)
        if dpsi(m, A, p, nu) > 0: lo = m
        else: hi = m
    return max(mp.mpf(0), psi(lo, A, p, nu), psi(hi, A, p, nu))
def H(r):
    r = mp.mpf(r)
    if r == 0: return mp.sqrt(lam / (1 + lam))
    y = 2 * r / (mp.sqrt(r * r + 1) + r); v = min(-mp.log(y), L)
    return mp.sqrt(-mp.expm1(-v)) - r * v
def Gam(c):
    c = mp.mpf(c); g = lambda U: mp.sqrt(lam * mp.exp(-U) / (1 + lam * mp.exp(-U)))
    S = lambda U: U + c - 2 - 2 * lam * mp.exp(-U)
    if S(0) >= 0: return g(0) * c
    lo, hi = mp.mpf(0), mp.mpf(10)
    for _ in range(300):
        m = (lo + hi) / 2
        if S(m) > 0: hi = m
        else: lo = m
    return max(g(lo) * (lo + c), g(hi) * (hi + c))

random.seed(7)
cases = []
for _ in range(1500):
    A = random.choice([0.0, random.uniform(0, 3), 10 ** random.uniform(-8, 1)])
    p = random.choice([0.0, random.uniform(0, 2), 10 ** random.uniform(-8, 1)])
    nu = random.choice([0.0, random.uniform(0, 3), 10 ** random.uniform(-8, 1), A * random.uniform(0.9, 1.1)])
    cases.append((A, p, nu))
out = subprocess.run([exe, "testT", str(P), str(Q)], input="\n".join("%s %s %s" % (a.hex(), b.hex(), c.hex()) for a, b, c in cases) + "\n",
                     capture_output=True, text=True).stdout.split()
bad = 0; worst = 0
for (A, p, nu), o in zip(cases, out):
    b = mp.mpf(float.fromhex(o)); t = tang_true(A, p, nu)
    if b < t: bad += 1; print("VIOLATION tangent", A, p, nu, b, t)
    if t > 1e-6: worst = max(worst, (b - t) / t)
print("tangent_ub: cases %d violations %d max rel excess %.3g" % (len(out), bad, worst))

hc = []
for _ in range(1500): hc.append(('H', random.choice([0.0, random.uniform(0, 3), 10 ** random.uniform(-6, 5)])))
for _ in range(1500): hc.append(('G', random.choice([0.0, random.uniform(0, 5), 10 ** random.uniform(-6, 1.5)])))
out = subprocess.run([exe, "testHG", str(P), str(Q)], input="\n".join("%s %s" % (k, v.hex()) for k, v in hc) + "\n",
                     capture_output=True, text=True).stdout.split()
bad = 0; wH = wG = 0
for (k, v), o in zip(hc, out):
    b = mp.mpf(float.fromhex(o)); t = H(v) if k == 'H' else Gam(v)
    if b < t: bad += 1; print("VIOLATION", k, v, b, t)
    if t > 1e-12:
        if k == 'H': wH = max(wH, (b - t) / t)
        else: wG = max(wG, (b - t) / t)
print("H_ub/Gam_ub: cases %d violations %d max rel excess H %.3g Gam %.3g" % (len(out), bad, wH, wG))
