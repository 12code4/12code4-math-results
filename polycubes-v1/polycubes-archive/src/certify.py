"""Exact-rational certificates for polycube growth constants (radius-2 grammar, geometric ansatz).

Theorem used (JOURNAL Entry 1, supersolution lemma): if rationals x, B > 0, q >= 1 satisfy
    x * F(k,P) <= B * q^k   for every slot structure (k,P),
with W = B q^(2d-2) and
    F(k,P) = sum_j [z^j] (1+qz)(1+2z+qz^2)^P (1+z)^(k-1-2P) * W^j * q^(-C(j,2)),
then lambda_d <= 1/x.  (k,P) ranges over k = 1..2d-1, P >= 0, s = k-1-2P >= 0, P + s <= d-1,
a superset of the slot sets that occur (the straight slot e is always present).

Usage: python3 certify.py build D1 D2 [outfile]   -> builds certificates, verifies them exactly
       python3 certify.py verify certfile          -> exact re-verification of a certificate file
"""
import sys, json, math
from fractions import Fraction as Fr

def cases(d):
    for k in range(1, 2*d):
        for P in range(0, d):
            s = k - 1 - 2*P
            if s < 0 or P + s > d - 1:
                continue
            yield k, P

def poly_coeffs(k, P, q):
    """Coefficients of (1+qz)(1+2z+qz^2)^P(1+z)^s, exact if q is a Fraction."""
    c = [1, q]
    def mul(a, b):
        r = [0]*(len(a)+len(b)-1)
        for i, x in enumerate(a):
            for j, y in enumerate(b):
                r[i+j] += x*y
        return r
    for _ in range(P): c = mul(c, [1, 2, q])
    for _ in range(k-1-2*P): c = mul(c, [1, 1])
    return c

def verify_exact(d, x, B, q):
    """True iff x*F(k,P) <= B q^k for all (k,P), in exact rational arithmetic. Returns (ok, worst ratio as float)."""
    assert q >= 1 and x > 0 and B > 0
    W = B * q**(2*d-2)
    qinv = 1/q
    # precompute W^j q^{-C(j,2)}
    wj = [Fr(1)]
    for j in range(1, 2*d):
        wj.append(wj[-1] * W * qinv**(j-1))
    worst = 0.0; ok = True
    for k, P in cases(d):
        c = poly_coeffs(k, P, q)
        F = sum(ci*wj[j] for j, ci in enumerate(c))
        lhs = x*F; rhs = B*q**k
        if lhs > rhs: ok = False
        worst = max(worst, float(lhs/rhs))
    return ok, worst

# ---------- float search for good parameters ----------
def float_fixed(d, x, q, it=200000):
    import numpy as np
    rows=[]; ks=[]
    for k, P in cases(d):
        c = poly_coeffs(k, P, q); r = [0.0]*(2*d); r[:len(c)] = c; rows.append(r); ks.append(k)
    M = np.array(rows, dtype=float); ks = np.array(ks, dtype=float)
    j = np.arange(2*d); qb = q**(-j*(j-1)/2.0); qk = q**(-ks)
    B = x
    for _ in range(it):
        W = B*q**(2*d-2)
        Bn = x*np.max((M@(W**j*qb))*qk)
        if not np.isfinite(Bn) or Bn > 1e8: return None
        if abs(Bn-B) < 1e-15*B: return Bn
        B = Bn
    return None

def best_x(d, q):
    lo, hi = 0.0, 1.0
    for _ in range(55):
        m = (lo+hi)/2
        if float_fixed(d, m, q) is not None: lo = m
        else: hi = m
    return lo

def optimise(d):
    f = lambda t: -best_x(d, 1+t/(2*d))
    a, b = 0.05, 4.0; g = (5**.5-1)/2
    c, e = b-g*(b-a), a+g*(b-a); fc, fe = f(c), f(e)
    for _ in range(40):
        if fc < fe: b, e, fe = e, c, fc; c = b-g*(b-a); fc = f(c)
        else: a, c, fc = c, e, fe; e = a+g*(b-a); fe = f(e)
    t = (a+b)/2
    return 1+t/(2*d)

def build(d, slack=2e-7):
    qf = optimise(d)
    q = Fr(round(qf*10**7), 10**7)
    xf = best_x(d, float(q))
    x = Fr(math.floor(xf*(1-slack)*10**12), 10**12)
    Bf = float_fixed(d, float(x), float(q))
    for bump in (1e-9, 1e-8, 1e-7, 1e-6):
        B = Fr(math.ceil(Bf*(1+bump)*10**15), 10**15)
        ok, worst = verify_exact(d, x, B, q)
        if ok: break
    assert ok, d
    bound = Fr(math.ceil(float(1/x)*10**6)+1, 10**6)   # rounded-up decimal bound
    assert bound >= 1/x
    return dict(d=d, q=str(q), B=str(B), x=str(x), worst_ratio=worst,
                bound_1_over_x=str(bound), bound_float=float(bound),
                excess_times_d=float((bound - Fr(0)) - 0) and (float(bound)-(2*d-3)*math.e)*d)

if __name__ == "__main__":
    if sys.argv[1] == "build":
        d1, d2 = int(sys.argv[2]), int(sys.argv[3])
        out = sys.argv[4] if len(sys.argv) > 4 else None
        certs = []
        for d in range(d1, d2+1):
            c = build(d); certs.append(c)
            print(d, c["bound_1_over_x"], "worst", round(c["worst_ratio"], 9), "excess*d", round(c["excess_times_d"], 4), flush=True)
        if out: json.dump(certs, open(out, "w"), indent=1)
    elif sys.argv[1] == "verify":
        for c in json.load(open(sys.argv[2])):
            d = c["d"]; x, B, q = Fr(c["x"]), Fr(c["B"]), Fr(c["q"])
            ok, worst = verify_exact(d, x, B, q)
            bnd = Fr(c["bound_1_over_x"])
            print(d, "ok" if ok and bnd >= 1/x else "FAIL", c["bound_1_over_x"], round(worst, 9))
