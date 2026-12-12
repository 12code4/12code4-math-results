# hall17 final conditions (real form, monotone in n >= NSTAR and in M >= c n^2), 60-digit Decimal.
# Prop D'(name): violator types D1, D2c, D2n (Thm 10), D3 (Thm 11), D4 (Thm 12) excluded if for some T>0, lam in [0,1]:
#  (C1) sup_{0<x<=1/T} f(x) < 1,  f(x) = a0 + a1 x + a2 x^2,
#       a0 = kmax w'^2 + lamn A0^2,  a1 = 1 + (2q-1) w' + 2 lamn A0 A1 - (1/2) t1s,
#       a2 = P2 + q(q-1)/kmin + lamn A1^2 - (1/2) b1s (b1s - t1s),
#       lamn = kmax/(2n), A0 = 1 + eta, A1 = q/kmin, w' = min(cbrt((1+1/sig)/M), 1/(cbrt M - 1)), eta = min(1/sig, X/(1-X)), X = M^(-1/3),
#       t1s = tau/kmax and b1s = yVmin/kmax evaluated at n = NSTAR (lower bounds for n >= NSTAR); needs b1s >= 1/2.
#  (C2) LHS* <= kappa sqrt(M),  LHS* = max((e+1) sqrt(Yh), (U/2) Yh M^(-1/6) + (e+1-U/2) M^(1/6)),
#       U = lam + (1-lam) u, kappa = delta (1 - theta(1-lam)) - theta lam > 0, Yh = (T kmax - Lmin)(1 + eta),
#       theta = tau (Yh - tau)/(2M) (Yh >= 2tau) else Yh^2/(8M).
import sys
from decimal import Decimal as D, getcontext
from fractions import Fraction as F
getcontext().prec = 60
NSTAR = 1000
def dec(x): x = F(x); return D(x.numerator) / D(x.denominator)
def cbrt(x): return x ** (D(1) / D(3))
CONF = {  # ex = kmax - n, q = #V classes in Case 1, delta, u, e, P2
 'D1':  dict(ex=1, q=1, delta=F(1,2),  u=2,  e=1,  P2=F(0)),
 'D2c': dict(ex=3, q=1, delta=F(1,2),  u=2,  e=1,  P2=F(0)),
 'D2n': dict(ex=3, q=2, delta=F(1,3),  u=4,  e=3,  P2=F(2,3)),
 'D3':  dict(ex=1, q=3, delta=F(4,15), u=8,  e=7,  P2=F(2)),
 'D4':  dict(ex=1, q=4, delta=F(8,35), u=16, e=15, P2=F(4)),
 'D4k3': dict(ex=3, q=4, delta=F(8,35), u=16, e=15, P2=F(4)),
}
def base(n, c, name):
    cf = CONF[name]; n = D(n); M = dec(c) * n * n; kmax = n + cf['ex']; q = cf['q']
    if name == 'D1':    kmin = M.sqrt(); Lmin = M.sqrt() - 1; yV = M.sqrt()
    elif name == 'D2c': kmin = 2 * M / (2 * n - 1); Lmin = kmin - 1; yV = kmin
    else:               kmin = M / (2 * n - 1); Lmin = q * (kmin - 1); yV = q * kmin
    return n, M, kmax, kmin, Lmin, yV
def coeffs(n, c, name):
    cf = CONF[name]; q = cf['q']
    n, M, kmax, kmin, Lmin, yV = base(n, c, name)
    sig = (M / kmax).sqrt(); X = 1 / cbrt(M)
    eta = min(1 / sig, X / (1 - X)); w = min(cbrt((1 + 1 / sig) / M), 1 / (cbrt(M) - 1))
    nS, MS, kmaxS, _, _, yVS = base(NSTAR, c, name)
    t1s = MS / (2 * nS) / kmaxS; b1s = yVS / kmaxS
    lamn = kmax / (2 * n); A0 = 1 + eta; A1 = q / kmin
    a0 = kmax * w * w + lamn * A0 * A0
    a1 = 1 + (2 * q - 1) * w + 2 * lamn * A0 * A1 - t1s / 2
    a2 = dec(cf['P2']) + q * (q - 1) / kmin + lamn * A1 * A1 - b1s * (b1s - t1s) / 2
    return a0, a1, a2, b1s, eta
def C1(n, c, name, T):
    if n < NSTAR: return False
    a0, a1, a2, b1s, _ = coeffs(n, c, name)
    if b1s < D(1) / 2: return False
    X = 1 / dec(T); cand = [a0, a0 + a1 * X + a2 * X * X]
    if a2 < 0:
        xv = -a1 / (2 * a2)
        if 0 < xv < X: cand.append(a0 + a1 * xv + a2 * xv * xv)
    return max(cand) < 1
def C2(n, c, name, T, lam):
    cf = CONF[name]; n_, M, kmax, kmin, Lmin, yV = base(n, c, name)
    sig = (M / kmax).sqrt(); X = 1 / cbrt(M); eta = min(1 / sig, X / (1 - X))
    T = dec(T); lam = dec(lam); u = dec(cf['u']); e = dec(cf['e']); delta = dec(cf['delta'])
    Y = (T * kmax - Lmin) * (1 + eta)
    if Y <= 0: return True
    tau = M / (2 * n_)
    th = tau * (Y - tau) / (2 * M) if Y >= 2 * tau else Y * Y / (8 * M)
    kap = delta * (1 - th * (1 - lam)) - th * lam
    if kap <= 0: return False
    U = lam + (1 - lam) * u; b = e + 1 - U / 2
    lhs = max((e + 1) * Y.sqrt(), U / 2 * Y / cbrt(M).sqrt() + b * cbrt(M).sqrt())
    return lhs <= kap * M.sqrt()
LAMS = [F(i, 4) for i in range(5)]
def ok(n, c, name, T, lam): return C1(n, c, name, T) and C2(n, c, name, T, lam)
def nR(c, name, T, lam, hi=10**14):
    if not ok(hi, c, name, T, lam): return None
    lo = NSTAR - 1
    if ok(NSTAR, c, name, T, lam): return NSTAR
    while hi - lo > 1:
        mid = (lo + hi) // 2
        if ok(mid, c, name, T, lam): hi = mid
        else: lo = mid
    return hi
def tgrid(lo, hi): return [F(i, 100) for i in range(int(lo * 100), int(hi * 100) + 1)]
GRIDS = {'D1': (F(3,2), F(4)), 'D2c': (F(3,2), F(4)), 'D2n': (F(3,2), F(4)), 'D3': (F(2), F(5)), 'D4': (F(2), F(6)), 'D4k3': (F(2), F(6))}
def row(name, c):
    G = tgrid(*GRIDS[name]); best = None
    for lam in LAMS:
        # coarse scan then refine near the best T for this lam
        for T in G:
            r = nR(c, name, T, lam)
            if r is not None and (best is None or r < best[0]): best = (r, T, lam)
    n0, Ts, ls = best
    fails = all(not ok(n0 - 1, c, name, T, lam) for T in G for lam in LAMS) if n0 > NSTAR else 'n0=NSTAR'
    spot = all(ok(x, c, name, Ts, ls) for x in (n0 + 1, n0 + 7, 2 * n0, 10 * n0, 1000 * n0))
    return n0, Ts, ls, fails, spot
if __name__ == "__main__":
    name = sys.argv[1]
    for cs in sys.argv[2:]:
        n0, Ts, ls, fails, spot = row(name, F(cs))
        print('%s c=%s n0=%d T*=%s lam*=%s | n0-1 fails for all %d T x %d lam: %s | spot n0+1,+7,2n0,10n0,1000n0: %s'
              % (name, cs, n0, Ts, ls, len(tgrid(*GRIDS[name])), len(LAMS), fails, spot), flush=True)
