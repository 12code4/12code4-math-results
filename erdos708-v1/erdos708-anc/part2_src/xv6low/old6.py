# Recheck of S23's rows XV6 and X6 (notes/hall-thm10-n0-below-1300-claude-2026-12-03.md, section 2), written from the
# note's displayed conditions, not from xv18.py / ref18.py.
#   XV6: (XV-C1) a0 < 1 and f(1/T) < 1, f = a0 + a1 x + a2 x^2 (convex);
#        (XV-C2) [L_min >= n-1: no violator] else kappa > 0 and max(2 sqrt(Yh), (U/2) Yh M^(-1/6) + b M^(1/6)) <= kappa sqrt(M).
#   X6:  (X-C1) a0 < 1 and a0 + (1 - A0 t*/2)/T < 1;  (X-C2) theta(Yh) < 1 and max(sqrt Yh, Yh M^(-1/6)/2 + M^(1/6)/2) <= (1-theta) sqrt M.
# Real form: M = c n^2.  Exact interval arithmetic (ia6.py); a float twin is used only to locate candidates.
# usage: old6.py c [c ...]      prints n0, (T*, lam*), certified PASS at n0, certified FAIL at n0-1 on the whole grid,
#                               the failing sub-condition counts at n0-1, and the binding case at n0-1.
import sys, math
from fractions import Fraction as Fr
sys.dont_write_bytecode = True
from ia6 import Iv, imin, imax, less, leq, all3, Psi

TGRID = [Fr(i, 100) for i in range(110, 401)]
LAMS = [Fr(i, 4) for i in range(5)]

def consts(n, c):
    n = Fr(n); M = Iv(Fr(c) * n * n)
    sig = (M / n).sqrt(); M3 = M.root(3); X = 1 / M3
    eta = imin(1 / sig, X / (1 - X))
    om = imin(((1 + 1 / sig) / M).root(3), 1 / (M3 - 1))
    return n, M, M3, eta, om

def xv6(n, c, T, lam, parts=False):
    n, M, M3, eta, om = consts(n, c); T = Fr(T); lam = Fr(lam)
    kmin = M / (2 * n - 1); A0 = 1 + eta; ts = Fr(c) / 2
    a0 = n * om * om + A0 * A0 / 2
    a1 = 1 + om + A0 / kmin - ts / 2
    a2 = 1 / (2 * kmin * kmin)
    x = 1 / T
    c1 = all3(less(a0, 1), less(a0 + a1 * x + a2 * x * x, 1))
    Lmin = kmin - 1; tau = M / (2 * n)
    if Lmin.lo >= n - 1:
        c2 = True
    else:
        if Lmin.hi >= n - 1: c2 = None
        else:
            Yh = (T * n - Lmin) * (1 + eta)
            dl = (1 + lam) / 2; rho = lam / dl; U = 2 - lam; b = 1 + lam / 2
            Zf = lambda L: (T * n - L) * (1 + eta) + 2 * rho * (L + 1)
            Zh = imax(Zf(Lmin), Zf(Iv(n - 1)))
            th = Psi(Zh, Fr(c) * n / 2) / (2 * M)
            kap = dl * (1 - th)
            m6 = M3.sqrt()
            lhs = imax(2 * Yh.sqrt(), U / 2 * Yh / m6 + b * m6)
            c2 = all3(less(0, kap), leq(lhs, kap * M.sqrt()))
    if parts: return c1, c2
    return all3(c1, c2)

def x6(n, c, T, lam=None, parts=False):
    n, M, M3, eta, om = consts(n, c); T = Fr(T)
    A0 = 1 + eta; ts = Fr(c) / 2
    a0 = n * om * om + A0 * A0 / 2
    c1 = all3(less(a0, 1), less(a0 + (1 - A0 * ts / 2) / T, 1))
    tau = M / (2 * n); Yh = T * n * (1 + eta)
    th = Psi(Yh, Fr(c) * n / 2) / (2 * M)
    m6 = M3.sqrt()
    lhs = imax(Yh.sqrt(), Yh / m6 / 2 + m6 / 2)
    c2 = all3(less(th, 1), leq(lhs, (1 - th) * M.sqrt()))
    if parts: return c1, c2
    return all3(c1, c2)

# ---- float twin (search only) ----
def _f(n, c, T, lam, kind):
    M = c * n * n; sig = math.sqrt(M / n); M3 = M ** (1 / 3); X = 1 / M3
    eta = min(1 / sig, X / (1 - X)); om = min(((1 + 1 / sig) / M) ** (1 / 3), 1 / (M3 - 1))
    A0 = 1 + eta; tau = M / (2 * n)
    Ps = lambda Z: tau * (Z - tau) if Z >= 2 * tau else Z * Z / 4
    a0 = n * om * om + A0 * A0 / 2
    if kind == 'XV':
        kmin = M / (2 * n - 1)
        a1 = 1 + om + A0 / kmin - c / 4; a2 = 1 / (2 * kmin * kmin); x = 1 / T
        if not (a0 < 1 and a0 + a1 * x + a2 * x * x < 1): return False
        Lmin = kmin - 1
        if Lmin >= n - 1: return True
        Yh = (T * n - Lmin) * (1 + eta); dl = (1 + lam) / 2; rho = lam / dl; U = 2 - lam; b = 1 + lam / 2
        Zh = max((T * n - L) * (1 + eta) + 2 * rho * (L + 1) for L in (Lmin, n - 1))
        kap = dl * (1 - Ps(Zh) / (2 * M))
        if kap <= 0: return False
        m6 = math.sqrt(M3)
        return max(2 * math.sqrt(Yh), U / 2 * Yh / m6 + b * m6) <= kap * math.sqrt(M)
    if not (a0 < 1 and a0 + (1 - A0 * c / 4) / T < 1): return False
    Yh = T * n * (1 + eta); th = Ps(Yh) / (2 * M)
    if th >= 1: return False
    m6 = math.sqrt(M3)
    return max(math.sqrt(Yh), Yh / m6 / 2 + m6 / 2) <= (1 - th) * math.sqrt(M)

def fthr(c, T, lam, kind, hi=10 ** 8):
    if not _f(hi, c, T, lam, kind): return None
    lo = 7
    while hi - lo > 1:
        mid = (lo + hi) // 2
        if _f(mid, c, T, lam, kind): hi = mid
        else: lo = mid
    return hi

def row(kind, c):
    cf = float(c); lams = LAMS if kind == 'XV' else [Fr(0)]
    best = None
    for lam in lams:
        for T in TGRID:
            t = fthr(cf, float(T), float(lam), kind)
            if t is not None and (best is None or t < best[0]): best = (t, T, lam)
    n0, Ts, ls = best
    fn = xv6 if kind == 'XV' else x6
    ok = fn(n0, c, Ts, ls)
    # exact search downward in case the float threshold is off by one
    while fn(n0 - 1, c, Ts, ls) is True:
        n0 -= 1; ok = True
    fails = {}; und = 0; allfail = True
    for lam in lams:
        for T in TGRID:
            r = fn(n0 - 1, c, T, lam, parts=True)
            v = all3(*r)
            if v is True: allfail = False
            if v is None: und += 1; allfail = False
            if v is False:
                key = ('C1' if r[0] is False else '') + ('C2' if r[1] is False else '')
                fails[key] = fails.get(key, 0) + 1
    later = all(fn(m, c, Ts, ls) is True for m in (n0 + 1, n0 + 10, 2 * n0, 10 * n0))
    return n0, Ts, ls, ok, allfail, und, fails, later, len(TGRID) * len(lams)

if __name__ == '__main__':
    for s in sys.argv[1:]:
        c = Fr(s)
        for kind in ('XV', 'X'):
            n0, Ts, ls, ok, allfail, und, fails, later, ng = row(kind, c)
            print('%s6 c=%s n0=%d T*=%s lam*=%s | PASS(n0) certified: %s | FAIL at n0-1 certified on all %d grid points: %s '
                  '(undecided %d; failing parts %s) | PASS at n0+1, n0+10, 2n0, 10n0: %s'
                  % (kind, s, n0, Ts, ls if kind == 'XV' else '-', ok, ng, allfail, und, fails, later), flush=True)
