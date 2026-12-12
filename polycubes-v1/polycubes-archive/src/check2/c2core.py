"""Checker's own implementation of the polycube bound (written before reading
src/certify.py, src/uniform.py, src/simp*.py, src/series.py, src/checker/,
src/referee_uniform/).  Exact rational arithmetic throughout (gmpy2.mpq).

Objects, from the journal statements only:
  slot structure (P, r): the straight slot e, P complete antipodal pairs and
      r single perpendicular slots; size k = 1 + 2P + r, with P + r <= d - 1.
  F(P, r; W, q) = sum over subsets C of the slot set of
      W^|C| * q^([e in C] + a(C) - binom(|C|, 2)),  a(C) = antipodal pairs in C.
  F_d(W, q) = F(d-1, 0; W, q)   (full straight set).
"""
from gmpy2 import mpq

E_LO = mpq(2718281828459045235, 10**18)      # e > E_LO
E_HI = mpq(2718281828459045236, 10**18)      # e < E_HI


def pmul(a, b, trunc=None):
    n = len(a) + len(b) - 1
    if trunc is not None:
        n = min(n, trunc + 1)
    out = [mpq(0)] * n
    for i, x in enumerate(a):
        if x == 0:
            continue
        for j, y in enumerate(b):
            if i + j >= n:
                break
            out[i + j] += x * y
    return out


def ppow(a, e, trunc=None):
    out = [mpq(1)]
    base = list(a)
    while e:
        if e & 1:
            out = pmul(out, base, trunc)
        e >>= 1
        if e:
            base = pmul(base, base, trunc)
    return out


def slot_poly(q, P, r, trunc=None):
    """coefficients c_j of (1 + q z)(1 + 2 z + q z^2)^P (1 + z)^r"""
    c = [mpq(1), mpq(q)]
    c = pmul(c, ppow([mpq(1), mpq(2), mpq(q)], P, trunc), trunc)
    c = pmul(c, ppow([mpq(1), mpq(1)], r, trunc), trunc)
    return c


def F_struct(W, q, P, r):
    W, q = mpq(W), mpq(q)
    c = slot_poly(q, P, r)
    total = mpq(0)
    wj = mpq(1)          # W^j
    qinv = 1 / q
    damp = mpq(1)        # q^(-binom(j,2))
    step = mpq(1)        # q^(-j)
    for j, cj in enumerate(c):
        total += cj * wj * damp
        wj *= W
        damp *= step     # binom(j+1,2) = binom(j,2) + j
        step *= qinv
    return total


def F_full(d, W, q):
    return F_struct(W, q, d - 1, 0)


def mu(d, W, q):
    W, q = mpq(W), mpq(q)
    return q * W / (1 + q * W) + (d - 1) * 2 * W * (1 + q * W) / (1 + 2 * W + q * W * W)


def K_upper(d, lam_upper):
    """upper bound on K = 2d(lam - (2d-3)e)/e, given a rational upper bound on lam"""
    return 2 * d * (mpq(lam_upper) / E_LO - (2 * d - 3))


def lead_params(d):
    """parameters of the lead's Entry 3: W = s + (9/2)s^2, q = 1 + s + (7/2)s^2 - 10 s^3"""
    s = mpq(1, 2 * d)
    return s + mpq(9, 2) * s**2, 1 + s + mpq(7, 2) * s**2 - 10 * s**3
