"""Exact rational certificate for a growth bound.

System: Y_v = x * sum_{terms of v} prod_{j in term} Y_j   (empty product = 1).
Lemma: if x0 > 0 and y in Q_{>0}^V satisfies  y_v >= x0 * sum prod y_j  for all v,
then every Y_v(x) (formal power series with nonnegative coefficients, defined as the
least fixed point / limit of iterates from 0) converges at x0 with Y_v(x0) <= y_v.
Hence its coefficients are <= y_v * x0^{-n}, and the growth rate is <= 1/x0.
Proof: by induction the k-th iterate Y^{(k)} (starting from 0) satisfies Y^{(k)}(x0) <= y,
by monotonicity; the coefficients of Y^{(k)} up to degree k agree with Y's.
"""
from fractions import Fraction
import gmpy2
from gmpy2 import mpq

def make_certificate(rules, x0, x1, solver_system, denom_bits=40):
    """x0 < x1 < critical point.  Compute LFP at x1 (float), round up to dyadic rationals."""
    T = solver_system.lfp(float(x1))
    assert T is not None
    D = 1 << denom_bits
    y = [mpq(int(t * D) + 2, D) for t in T]   # round up
    return y

def verify(rules, x0, y):
    x0 = mpq(x0)
    worst = None
    for v, rr in enumerate(rules):
        s = mpq(0)
        for term in rr:
            p = mpq(1)
            for j in term:
                p *= y[j]
            s += p
        lhs = x0 * s
        if not lhs <= y[v]:
            return False, v
        ratio = lhs / y[v]
        if worst is None or ratio > worst:
            worst = ratio
    return True, worst
