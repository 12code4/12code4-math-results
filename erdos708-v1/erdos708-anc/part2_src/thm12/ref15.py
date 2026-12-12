# hall15: independent second checker for the binding Prop D3 rows (written from the formulas (J7), (Q3) of the
# Theorem 11 note, not from new11.py/ref11.py).  Exact Fractions; square and cube roots by integer roots at scale
# 10^40 with directed rounding.  certify_pass: every rounding against the claim; certify_fail: every rounding in the
# claim's favour (so a certified failure is a genuine failure of the real-form condition).
# usage: ref15.py c n0 Tstar
import sys
from fractions import Fraction as F
from math import isqrt
S = 10 ** 40
def fl(x): return x.numerator // x.denominator
def sqrt_lo(x): return F(isqrt(fl(x * S * S)), S)
def sqrt_hi(x): return F(isqrt(fl(x * S * S)) + 1, S)
def icbrt(N):
    lo, hi = 0, 1
    while hi ** 3 <= N: hi *= 2
    while hi - lo > 1:
        m = (lo + hi) // 2
        if m ** 3 <= N: lo = m
        else: hi = m
    return lo
def cbrt_lo(x): return F(icbrt(fl(x * S ** 3)), S)
def cbrt_hi(x): return F(icbrt(fl(x * S ** 3)) + 1, S)
def conds(n, c, T, favour):
    # favour=False: bounds against the claim (to certify pass); favour=True: in favour (to certify failure)
    M = c * n * n; kmax = n + 1; kmin = M / (2 * n - 1); Lmin = 3 * (M / (2 * n - 1) - 1); tau = M / (2 * n)
    s2 = M / kmax                                  # sigma^2
    sig = sqrt_hi(s2) if favour else sqrt_lo(s2)   # against: small sigma
    inv = 1 / sig
    om = cbrt_lo((1 + inv) / M) if favour else cbrt_hi((1 + inv) / M)
    J = 1 / T + 2 / T ** 2 + kmax * om * om + 5 * om / T + 6 / (T * T * kmin) + (F(kmax) / (2 * n)) * (1 + inv + 3 / (T * kmin)) ** 2
    Y = (T * kmax - Lmin) * (1 + inv)
    th = tau * (Y - tau) / (2 * M) if Y >= 2 * tau else Y * Y / (8 * M)
    rs = sqrt_hi(sig) if favour else sqrt_lo(sig)
    lhs = 4 * (Y / rs + (sqrt_lo(Y) if favour else sqrt_hi(Y)))
    rhs = (1 - th) * F(4, 15) * (sqrt_hi(M) if favour else sqrt_lo(M))
    return J, th, lhs, rhs, Y
def certify_pass(n, c, T):
    J, th, lhs, rhs, Y = conds(n, c, T, False)
    return J < 1 and Y > 0 and th < 1 and lhs <= rhs
def certify_fail(n, c, T):
    J, th, lhs, rhs, Y = conds(n, c, T, True)
    return J >= 1 or th >= 1 or lhs > rhs
if __name__ == "__main__":
    c = F(sys.argv[1]); n0 = int(sys.argv[2]); Ts = F(sys.argv[3])
    grid = [F(300 + i, 100) for i in range(301)]
    p = certify_pass(n0, c, Ts)
    f = all(certify_fail(n0 - 1, c, T) for T in grid)
    print('ref15 D3 c', c, 'n0', n0, 'T*', Ts, '| certified pass at n0:', p, '| certified fail at n0-1 for all 301 grid T:', f, flush=True)
