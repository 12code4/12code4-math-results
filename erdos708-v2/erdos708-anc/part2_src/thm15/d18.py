# hall18: Props D1, D2c, D2n of Theorem 10 with the hybrid Case 2 (notes.md, section 4), real form, 60-digit Decimal.
#  (C1) = Case 1' of hall17 (h17.py), unchanged, with the freezing point NSTAR as a parameter (t*, b* evaluated at
#       n = NSTAR are lower bounds for n >= NSTAR; needs b* >= 1/2).
#  (C2h) hybrid Case 2: lam in [0,1], spare_i >= lam*(Bonferroni spare) + (1-lam)*(density spare):
#       dl = lam + (1-lam) delta, rho = lam/dl, U = lam + (1-lam) u, unit per class E = lam (1+q) + (1-lam)(e+1),
#       b = E - U/2, Yh = (T kmax - Lmin)(1+eta), Zh = max over L in [Lmin, Lup] of (T kmax - L)(1+eta) + 2 rho (L+q),
#       Lup = kmax - 1 (q = 1); for D2n instead Zh = max over y in [M/n, (5/4)(kmax+2)] of (T kmax - y + 2)(1+eta) + 2 rho y; theta = Psi(Zh)/(2M), kappa = dl (1 - theta) > 0,
#       max(E sqrt(Yh), (U/2) Yh M^(-1/6) + b M^(1/6)) <= kappa sqrt(M).
# usage: d18.py name NSTAR c [c ...]
import sys
from decimal import Decimal as D, getcontext
from fractions import Fraction as F
getcontext().prec = 60
def dec(x): x = F(x); return D(x.numerator) / D(x.denominator)
def cbrt(x): return x ** (D(1) / D(3))
CONF = {  # ex = kmax - n, q, delta, u, e, P2  (as h17.py)
 'D1':  dict(ex=1, q=1, delta=F(1,2),  u=2,  e=1,  P2=F(0)),
 'D2c': dict(ex=3, q=1, delta=F(1,2),  u=2,  e=1,  P2=F(0)),
 'D2n': dict(ex=3, q=2, delta=F(1,3),  u=4,  e=3,  P2=F(2,3)),
 # D2n5: Case 1 V-V term from |S(v) ∩ S(w)| < 1 + M/lcm(v,w) <= 1 + y_V/5 and y_V < (5/4)(k+2) (notes.md 4.4):
 #       ordered V-V gcd part < (k+2)/2, i.e. P2 x^2 with P2 = 1/2 + 1/kmin
 'D2n5': dict(ex=3, q=2, delta=F(1,3),  u=4,  e=3,  P2=F(1,2), P2k=1),
}
def base(n, c, name):
    cf = CONF[name]; n = D(n); M = dec(c) * n * n; kmax = n + cf['ex']; q = cf['q']
    if name == 'D1':    kmin = M.sqrt(); Lmin = M.sqrt() - 1; yV = M.sqrt()
    elif name == 'D2c': kmin = 2 * M / (2 * n - 1); Lmin = kmin - 1; yV = kmin
    else:               kmin = M / (2 * n - 1); Lmin = q * (kmin - 1); yV = q * kmin
    return n, M, kmax, kmin, Lmin, yV
def C1(n, c, name, T, NSTAR):
    if n < NSTAR: return False
    cf = CONF[name]; q = cf['q']
    n_, M, kmax, kmin, Lmin, yV = base(n, c, name)
    sig = (M / kmax).sqrt(); X = 1 / cbrt(M)
    eta = min(1 / sig, X / (1 - X)); w = min(cbrt((1 + 1 / sig) / M), 1 / (cbrt(M) - 1))
    nS, MS, kmaxS, _, _, yVS = base(NSTAR, c, name)
    t1s = MS / (2 * nS) / kmaxS; b1s = yVS / kmaxS
    if b1s < D(1) / 2: return False
    lamn = kmax / (2 * n_); A0 = 1 + eta; A1 = q / kmin
    a0 = kmax * w * w + lamn * A0 * A0
    a1 = 1 + (2 * q - 1) * w + 2 * lamn * A0 * A1 - t1s / 2
    a2 = dec(cf['P2']) + (1 / kmin if cf.get('P2k') else 0) + q * (q - 1) / kmin + lamn * A1 * A1 - b1s * (b1s - t1s) / 2
    x = 1 / dec(T); cand = [a0, a0 + a1 * x + a2 * x * x]
    if a2 < 0:
        xv = -a1 / (2 * a2)
        if 0 < xv < x: cand.append(a0 + a1 * xv + a2 * xv * xv)
    return max(cand) < 1
def Psi(Z, tau): return tau * (Z - tau) if Z >= 2 * tau else Z * Z / 4
def C2h(n, c, name, T, lam):
    cf = CONF[name]; q = cf['q']
    n_, M, kmax, kmin, Lmin, yV = base(n, c, name)
    sig = (M / kmax).sqrt(); X = 1 / cbrt(M); eta = min(1 / sig, X / (1 - X))
    T = dec(T); lam = dec(lam); u = dec(cf['u']); e = dec(cf['e']); delta = dec(cf['delta'])
    Lup = kmax - 1 if q == 1 else 4 * kmax / 3
    if Lmin >= Lup: return True
    Yh = (T * kmax - Lmin) * (1 + eta)
    if Yh <= 0: return True
    tau = M / (2 * n_)
    dl = lam + (1 - lam) * delta; rho = lam / dl; U = lam + (1 - lam) * u; E = lam * (1 + q) + (1 - lam) * (e + 1)
    b = E - U / 2
    if name.startswith('D2n'):
        # y_V = y_v + y_w in [M/n, (5/4)(kmax + 2)], L_V > y_V - 2 (notes.md, section 4)
        Fz = lambda y: (T * kmax - y + 2) * (1 + eta) + 2 * rho * y
        Zh = max(Fz(M / n_), Fz(D(5) / 4 * (kmax + 2)))
    else:
        Fz = lambda L: (T * kmax - L) * (1 + eta) + 2 * rho * (L + q)
        Zh = max(Fz(Lmin), Fz(Lup))
    th = Psi(Zh, tau) / (2 * M); kap = dl * (1 - th)
    if kap <= 0: return False
    m6 = cbrt(M).sqrt()
    lhs = max(E * Yh.sqrt(), U / 2 * Yh / m6 + b * m6)
    return lhs <= kap * M.sqrt()
LAMS = [F(i, 4) for i in range(5)]
def ok(n, c, name, T, lam, NSTAR): return C1(n, c, name, T, NSTAR) and C2h(n, c, name, T, lam)
def nR(c, name, T, lam, NSTAR, hi=10**9):
    if not ok(hi, c, name, T, lam, NSTAR): return None
    if ok(NSTAR, c, name, T, lam, NSTAR): return NSTAR
    lo = NSTAR
    while hi - lo > 1:
        mid = (lo + hi) // 2
        if ok(mid, c, name, T, lam, NSTAR): hi = mid
        else: lo = mid
    return hi
TG = [F(i, 100) for i in range(150, 401)]
def row(name, c, NSTAR):
    best = None
    for lam in LAMS:
        for T in TG:
            r = nR(c, name, T, lam, NSTAR)
            if r is not None and (best is None or r < best[0]): best = (r, T, lam)
    n0, Ts, ls = best
    fails = all(not ok(n0 - 1, c, name, T, lam, NSTAR) for T in TG for lam in LAMS) if n0 > NSTAR else 'n0=NSTAR'
    spot = all(ok(x, c, name, Ts, ls, NSTAR) for x in (n0 + 1, n0 + 7, 2 * n0, 10 * n0, 1000 * n0, 10 ** 7))
    return n0, Ts, ls, fails, spot
if __name__ == "__main__":
    name = sys.argv[1]; NSTAR = int(sys.argv[2])
    for cs in sys.argv[3:]:
        n0, Ts, ls, fails, spot = row(name, F(cs), NSTAR)
        print('%s(hybrid) N*=%d c=%s n0=%d T*=%s lam*=%s | n0-1 fails for all %d (T,lam): %s | spot n0+1,+7,2n0,10n0,1000n0,1e7: %s'
              % (name, NSTAR, cs, n0, Ts, ls, len(TG) * len(LAMS), fails, spot), flush=True)
