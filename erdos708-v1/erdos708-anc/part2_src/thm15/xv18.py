# hall18: Props XV6 (V(P) = {v}, v^2 > M) and X6 (V(P) = empty), real form at M = c n^2, 60-digit Decimal.
# Conditions (notes.md, section 2):
#  common: kmax = n, sig = sqrt(M/n), X = M^(-1/3), eta = min(1/sig, X/(1-X)),
#          w' = min(cbrt((1+1/sig)/M), 1/(cbrt(M)-1)), A0 = 1 + eta, ts = c/2 (tau/kmax >= c/2).
#  XV6 (C1) f(x) = a0 + a1 x + a2 x^2 < 1 on [0, 1/T]:  a0 = n w'^2 + A0^2/2,
#            a1 = 1 + w' + A0/kmin - ts/2, a2 = 1/(2 kmin^2),  kmin = M/(2n-1).
#      (C2) lam in [0,1]: dl = (1+lam)/2, rho = lam/dl, U = 2 - lam, b = 1 + lam/2, Lmin = M/(2n-1) - 1,
#            Yh = (T n - Lmin)(1+eta), Zh = max over L in [Lmin, n-1] of (T n - L)(1+eta) + 2 rho (L+1),
#            theta = Psi(Zh)/(2M), kappa = dl (1 - theta) > 0,
#            max(2 sqrt(Yh), (U/2) Yh M^(-1/6) + b M^(1/6)) <= kappa sqrt(M).
#  X6  (C1) n w'^2 + A0^2/2 + (1 - A0 ts/2) x < 1 at x = 0 and x = 1/T.
#      (C2) Yh = T n (1+eta), theta = Psi(Yh)/(2M) < 1, max(sqrt(Yh), Yh M^(-1/6)/2 + M^(1/6)/2) <= (1-theta) sqrt(M).
#  Psi(Z) = tau (Z - tau) if Z >= 2 tau else Z^2/4, tau = M/(2n).
# usage: xv18.py XV|X c [c ...]
import sys
from decimal import Decimal as D, getcontext
from fractions import Fraction as F
getcontext().prec = 60
NMIN = 8
def dec(x): x = F(x); return D(x.numerator) / D(x.denominator)
def cbrt(x): return x ** (D(1) / D(3))
def common(n, c):
    n = D(n); c = dec(c); M = c * n * n
    sig = (M / n).sqrt(); Mc = cbrt(M); X = 1 / Mc
    eta = min(1 / sig, X / (1 - X)); w = min(cbrt((1 + 1 / sig) / M), 1 / (Mc - 1))
    return n, c, M, sig, Mc, eta, w
def Psi(Z, tau): return tau * (Z - tau) if Z >= 2 * tau else Z * Z / 4
def XV_C1(n, c, T):
    n, c, M, sig, Mc, eta, w = common(n, c); T = dec(T)
    kmin = M / (2 * n - 1); A0 = 1 + eta; ts = c / 2
    a0 = n * w * w + A0 * A0 / 2; a1 = 1 + w + A0 / kmin - ts / 2; a2 = 1 / (2 * kmin * kmin)
    x = 1 / T
    return a0 < 1 and a0 + a1 * x + a2 * x * x < 1
def XV_C2(n, c, T, lam):
    n, c, M, sig, Mc, eta, w = common(n, c); T = dec(T); lam = dec(lam)
    tau = M / (2 * n); Lmin = M / (2 * n - 1) - 1
    if Lmin >= n - 1: return True                       # no violator of this type: L_v >= k
    Yh = (T * n - Lmin) * (1 + eta)
    if Yh <= 0: return True
    dl = (1 + lam) / 2; rho = lam / dl; U = 2 - lam; b = 1 + lam / 2
    Fz = lambda L: (T * n - L) * (1 + eta) + 2 * rho * (L + 1)
    Zh = max(Fz(Lmin), Fz(n - 1))
    th = Psi(Zh, tau) / (2 * M); kap = dl * (1 - th)
    if kap <= 0: return False
    m6 = Mc.sqrt()
    lhs = max(2 * Yh.sqrt(), U / 2 * Yh / m6 + b * m6)
    return lhs <= kap * M.sqrt()
def X_C1(n, c, T):
    n, c, M, sig, Mc, eta, w = common(n, c); T = dec(T)
    A0 = 1 + eta; ts = c / 2
    a0 = n * w * w + A0 * A0 / 2; a1 = 1 - A0 * ts / 2
    return a0 < 1 and a0 + a1 / T < 1
def X_C2(n, c, T):
    n, c, M, sig, Mc, eta, w = common(n, c); T = dec(T)
    tau = M / (2 * n); Yh = T * n * (1 + eta)
    th = Psi(Yh, tau) / (2 * M)
    if th >= 1: return False
    m6 = Mc.sqrt()
    lhs = max(Yh.sqrt(), Yh / m6 / 2 + m6 / 2)
    return lhs <= (1 - th) * M.sqrt()
LAMS = [F(i, 4) for i in range(5)]
def okXV(n, c, T, lam): return n >= NMIN and XV_C1(n, c, T) and XV_C2(n, c, T, lam)
def okX(n, c, T, lam=None): return n >= NMIN and X_C1(n, c, T) and X_C2(n, c, T)
def thr(ok, c, T, lam, hi=10**9):
    if not ok(hi, c, T, lam): return None
    lo = NMIN - 1
    if ok(NMIN, c, T, lam): return NMIN
    while hi - lo > 1:
        mid = (lo + hi) // 2
        if ok(mid, c, T, lam): hi = mid
        else: lo = mid
    return hi
TGRID = [F(i, 100) for i in range(110, 401)]
def row(kind, c):
    ok = okXV if kind == 'XV' else okX; lams = LAMS if kind == 'XV' else [None]
    best = None
    for lam in lams:
        for T in TGRID:
            r = thr(ok, c, T, lam)
            if r is not None and (best is None or r < best[0]): best = (r, T, lam)
    n0, Ts, ls = best
    fails = all(not ok(n0 - 1, c, T, lam) for T in TGRID for lam in lams)
    spot = all(ok(x, c, Ts, ls) for x in (n0 + 1, n0 + 7, 2 * n0, 10 * n0, 1000 * n0, 10 ** 7))
    return n0, Ts, ls, fails, spot, len(TGRID) * len(lams)
if __name__ == "__main__":
    kind = sys.argv[1]
    for cs in sys.argv[2:]:
        n0, Ts, ls, fails, spot, ng = row(kind, F(cs))
        print('%s6 c=%s n0=%d T*=%s lam*=%s | n0-1 fails for all %d grid points: %s | spot n0+1,+7,2n0,10n0,1000n0,1e7: %s'
              % (kind, cs, n0, Ts, ls, ng, fails, spot), flush=True)
