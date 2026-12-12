"""Rigorous upper bounds for xi_q(d) = d^(q-1) * sup_{t in [0,1]} (t F/(1+F))^(q/2), F = lam (1-t)^d.
(Hard-core model, message asinh(sqrt R); the per-node contraction of SSSY 2017 Sec. 4, restricted to
integer numbers of children d.)  lam and q are exact rationals.

sup h, h(t) = t F(t)/(1+F(t)): on a cell [a,b], t <= b and F(t) <= F(a) (F decreasing), and F/(1+F)
is increasing, so h <= b * F(a)/(1+F(a)) exactly in rational arithmetic.  Cells: a uniform grid of
N cells, then the cells whose bound exceeds the best lower value are subdivided (branch and bound).
The irrational powers are evaluated in mpmath interval arithmetic (outward rounding); the upper end
is reported and rounded up to a dyadic rational P/2^40.
Usage: python3 -I xi_bounds.py LAM_NUM/LAM_DEN Q_NUM/Q_DEN [dmax]
"""
import sys
from fractions import Fraction as Fr
from mpmath import iv, mp, mpf

def sup_h(lam, d, N=4000, depth=12):
    cells = [(Fr(i, N), Fr(i + 1, N)) for i in range(N)]
    def ub(a, b):
        F = lam * (1 - a) ** d
        return b * F / (1 + F)
    def h(t):
        F = lam * (1 - t) ** d
        return t * F / (1 + F)
    lower = max(h(Fr(i, N)) for i in range(N + 1))
    for _ in range(depth):
        nxt = []
        for a, b in cells:
            if ub(a, b) > lower:
                m = (a + b) / 2
                lower = max(lower, h(m))
                nxt += [(a, m), (m, b)]
        cells = nxt
        if not cells: break
    upper = max([lower] + [ub(a, b) for a, b in cells])
    return lower, upper

def xi_upper(lam, q, d):
    lo, up = sup_h(lam, d)
    iv.prec = 200
    qi = iv.mpf([q.numerator, q.numerator]) / q.denominator
    upI = iv.mpf([up.numerator, up.numerator]) / up.denominator
    val = iv.power(iv.mpf(d), qi - 1) * iv.power(upI, qi / 2)
    loI = iv.mpf([lo.numerator, lo.numerator]) / lo.denominator
    vlo = iv.power(iv.mpf(d), qi - 1) * iv.power(loI, qi / 2)
    return vlo.a, val.b, float(up - lo)

if __name__ == "__main__":
    lam = Fr(sys.argv[1]); q = Fr(sys.argv[2]); dmax = int(sys.argv[3]) if len(sys.argv) > 3 else 4
    print("lam", lam, "=", float(lam), " q", q, "=", float(q))
    prev = 0
    for d in range(1, dmax + 1):
        lo, up, gap = xi_upper(lam, q, d)
        mp.prec = 200
        P = int(mp.ceil(mpf(up) * 2 ** 40))      # upper bound as P/2^40 (mpf(up) is exact binary)
        P = max(P, prev); prev = P                 # alpha_d = max_{k<=d} xi_q(k): monotone
        print("d %d  xi in [%s, %s]  h-gap %.2e  alpha_upper P/2^40 with P = %d (%.12f)" % (d, mp.nstr(lo, 15), mp.nstr(up, 15), gap, P, P / 2 ** 40))
