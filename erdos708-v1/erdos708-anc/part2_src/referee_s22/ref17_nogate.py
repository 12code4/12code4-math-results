# hall17 second checker (independent of h17.py): exact Fractions with interval arithmetic; square and cube roots
# by integer roots at scale 10^30 with outward rounding.  certified pass: every bound rounded against the claim;
# certified failure: the coded condition is false for every real value in the intervals.
# usage: ref17.py name c n0 Tstar lamstar Tlo Thi     (T grid Tlo..Thi step 1/100, lam in {0,1/4,1/2,3/4,1})
import sys
from fractions import Fraction as F
from math import isqrt
S = 10 ** 30
def icb(N):
    lo, hi = 0, 1
    while hi ** 3 <= N: hi *= 2
    while hi - lo > 1:
        m = (lo + hi) // 2
        if m ** 3 <= N: lo = m
        else: hi = m
    return lo
def fl(x): return x.numerator // x.denominator
class I:
    def __init__(s, lo, hi=None): s.lo = F(lo); s.hi = F(lo) if hi is None else F(hi)
    def __add__(s, o): o = o if isinstance(o, I) else I(o); return I(s.lo + o.lo, s.hi + o.hi)
    __radd__ = __add__
    def __neg__(s): return I(-s.hi, -s.lo)
    def __sub__(s, o): o = o if isinstance(o, I) else I(o); return s + (-o)
    def __rsub__(s, o): return I(o) - s
    def __mul__(s, o):
        o = o if isinstance(o, I) else I(o); p = [s.lo * o.lo, s.lo * o.hi, s.hi * o.lo, s.hi * o.hi]; return I(min(p), max(p))
    __rmul__ = __mul__
    def inv(s): assert s.lo > 0; return I(1 / s.hi, 1 / s.lo)
    def __truediv__(s, o): o = o if isinstance(o, I) else I(o); return s * o.inv()
    def __rtruediv__(s, o): return I(o) * s.inv()
def isq(x):   # sqrt of interval x >= 0
    lo = F(isqrt(fl(x.lo * S * S)), S); hi = F(isqrt(fl(x.hi * S * S)) + 1, S); return I(lo, hi)
def icbr(x):
    lo = F(icb(fl(x.lo * S ** 3)), S); hi = F(icb(fl(x.hi * S ** 3)) + 1, S); return I(lo, hi)
def imin(a, b): return I(min(a.lo, b.lo), min(a.hi, b.hi))
def imax(a, b): return I(max(a.lo, b.lo), max(a.hi, b.hi))
P = {'D1': (1, 1, F(1, 2), 2, 1, F(0)), 'D2c': (3, 1, F(1, 2), 2, 1, F(0)), 'D2n': (3, 2, F(1, 3), 4, 3, F(2, 3)),
     'D3': (1, 3, F(4, 15), 8, 7, F(2)), 'D4': (1, 4, F(8, 35), 16, 15, F(4)), 'D4k3': (3, 4, F(8, 35), 16, 15, F(4))}
NSTAR = 1000
def basic(n, c, name):
    ex, q = P[name][0], P[name][1]
    M = I(c * n * n); kmax = I(n + ex)
    if name == 'D1': kmin = isq(M); Lmin = kmin - 1; yV = kmin
    elif name == 'D2c': kmin = 2 * M / (2 * n - 1); Lmin = kmin - 1; yV = kmin
    else: kmin = M / (2 * n - 1); Lmin = q * (kmin - 1); yV = q * kmin
    return M, kmax, kmin, Lmin, yV
def conds(n, c, name, T, lam):
    ex, q, delta, u, e, P2 = P[name]
    M, kmax, kmin, Lmin, yV = basic(n, c, name)
    sig = isq(M / kmax); Mc = icbr(M); X = Mc.inv()
    eta = imin(sig.inv(), X / (1 - X))
    w = imin(icbr((1 + sig.inv()) / M), (Mc - 1).inv())
    MS, kmaxS, _, _, yVS = basic(NSTAR, c, name)
    t1 = MS / (2 * NSTAR) / kmaxS; b1 = yVS / kmaxS
    ln = kmax / (2 * n); A0 = 1 + eta; A1 = q / kmin
    a0 = kmax * w * w + ln * A0 * A0
    a1 = 1 + (2 * q - 1) * w + 2 * ln * A0 * A1 - t1 * F(1, 2)
    a2 = P2 + q * (q - 1) / kmin + ln * A1 * A1 - b1 * (b1 - t1) * F(1, 2)
    tau = M / (2 * n)
    Y = (T * kmax - Lmin) * (1 + eta)
    def Psi(y, t): return t * (y - t) if y >= 2 * t else y * y / 4
    th = I(Psi(Y.lo, tau.hi) / (2 * M.hi), Psi(Y.hi, tau.lo) / (2 * M.lo)) if Y.lo > 0 else None
    return a0, a1, a2, b1, Y, th, M, Mc
def supq(a0, a1, a2, X):
    c = [a0, a0 + a1 * X + a2 * X * X]
    if a2 < 0:
        xv = -a1 / (2 * a2)
        if 0 < xv < X: c.append(a0 + a1 * xv + a2 * xv * xv)
    return max(c)
def cpass(n, c, name, T, lam):
    ex, q, delta, u, e, P2 = P[name]
    a0, a1, a2, b1, Y, th, M, Mc = conds(n, c, name, T, lam)
    if n < NSTAR: return False  # referee: b*>=1/2 gate removed (swapped replacement order)
    if supq(a0.hi, a1.hi, a2.hi, 1 / T) >= 1: return False
    if Y.hi <= 0: return True
    if Y.lo <= 0: return False
    kap = delta * (1 - th.hi * (1 - lam)) - th.hi * lam          # lower bound of kappa
    if kap <= 0: return False
    U = lam + (1 - lam) * u; b = e + 1 - U / 2
    Mh = isq(Mc)                                                     # M^(1/6)
    lhs = max((e + 1) * isq(Y).hi, (U / 2 * Y / Mh + b * Mh).hi)
    return lhs <= kap * isq(M).lo
def cfail(n, c, name, T, lam):   # certified: coded condition false
    ex, q, delta, u, e, P2 = P[name]
    a0, a1, a2, b1, Y, th, M, Mc = conds(n, c, name, T, lam)
    if n < NSTAR: return True  # referee: gate removed
    X = 1 / T
    # C1 fails for sure if the lower quadratic already reaches 1 at a candidate point
    if supq(a0.lo, a1.lo, a2.lo, X) >= 1: return True
    if Y.hi <= 0: return False
    if Y.lo <= 0: return False   # cannot certify
    kap = delta * (1 - th.lo * (1 - lam)) - th.lo * lam          # upper bound of kappa
    if kap <= 0: return True
    U = lam + (1 - lam) * u; b = e + 1 - U / 2
    Mh = isq(Mc)
    lhs = max((e + 1) * isq(Y).lo, (U / 2 * Y / Mh + b * Mh).lo)
    return lhs > kap * isq(M).hi
if __name__ == "__main__":
    name, c, n0, Ts, ls, Tlo, Thi = sys.argv[1], F(sys.argv[2]), int(sys.argv[3]), F(sys.argv[4]), F(sys.argv[5]), F(sys.argv[6]), F(sys.argv[7])
    G = [F(i, 100) for i in range(int(Tlo * 100), int(Thi * 100) + 1)]; L = [F(i, 4) for i in range(5)]
    p = cpass(n0, c, name, Ts, ls)
    f = all(cfail(n0 - 1, c, name, T, lam) for T in G for lam in L)
    print('%s c=%s: certified pass at (n0=%d, T=%s, lam=%s): %s | certified failure at n0-1 for all %d (T, lam): %s'
          % (name, c, n0, Ts, ls, p, len(G) * len(L), f), flush=True)
