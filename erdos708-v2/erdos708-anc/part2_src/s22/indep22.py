# Independent check of (C1), (C2) of Proposition r22:Dprime (rowsS22.tex), written from the statement in
# that file only (not from h17.py / ref17.py). mpmath interval arithmetic, 50 digits, outward rounding.
# usage: indep22.py q ex c n T lam     -> prints PASS/FAIL (certified) for the row at (n, M = c n^2).
import sys
from fractions import Fraction as F
from mpmath import iv
iv.dps = 50
def cbrt(x): return iv.exp(iv.log(x) / 3)
NSTAR = 1000
DM = {2: F(1, 3), 3: F(4, 15), 4: F(8, 35)}
def I(x):
    x = F(x); return iv.mpf(x.numerator) / x.denominator
def data(q, ex, c, n):
    n = I(n); M = I(c) * n * n; km = n + ex
    yo = M / (2 * n - 1); tau = M / (2 * n)
    sig = iv.sqrt(M / km); X = 1 / cbrt(M)
    e1 = 1 / sig; e2 = X / (1 - X); eta = iv.mpf([min(e1.a, e2.a), min(e1.b, e2.b)])
    w1 = cbrt((1 + 1 / sig) / M); w2 = 1 / (cbrt(M) - 1)
    om = iv.mpf([min(w1.a, w2.a), min(w1.b, w2.b)])
    return n, M, km, yo, tau, eta, om
def C1(q, ex, c, n, T):
    P2 = F(q * (q - 1), 3)
    n_, M, km, yo, tau, eta, om = data(q, ex, c, n)
    tsF = c * NSTAR / (2 * (NSTAR + ex)); bsF = q * c * NSTAR**2 / ((2 * NSTAR - 1) * (NSTAR + ex))
    ts = I(tsF); bs = I(bsF)                                # t*, b* exact rationals frozen at N*
    if bsF < F(1, 2): return False
    lam = km / (2 * n_); A0 = 1 + eta; A1 = q / yo
    a0 = km * om * om + lam * A0 * A0
    a1 = 1 + (2 * q - 1) * om + 2 * lam * A0 * A1 - ts / 2
    a2 = I(P2) + q * (q - 1) / yo + lam * A1 * A1 - bs * (bs - ts) / 2
    X = 1 / I(T)
    sup = a0 + X * iv.mpf(max(0, a1.b, (a1 + a2 * X).b))
    return sup.b < 1
def C2(q, ex, c, n, T, lam):
    d = I(DM[q]); u = 2 ** q; e = 2 ** q - 1
    n_, M, km, yo, tau, eta, om = data(q, ex, c, n)
    Lmin = q * (yo - 1)
    Yh = (I(T) * km - Lmin) * (1 + eta)
    if Yh.b <= 0: return True
    if Yh.a <= 0: return False
    # theta = Psi(Yh)/(2M), Psi nondecreasing: use the upper end of Yh
    Y = iv.mpf(Yh.b)
    th = tau * (Y - tau) / (2 * M) if (Y - 2 * tau).a >= 0 else (Y * Y / (8 * M) if (Y - 2 * tau).b < 0 else
         iv.mpf(max((tau * (Y - tau) / (2 * M)).b, (Y * Y / (8 * M)).b)))
    L = I(lam); U = L + (1 - L) * u; b = (e + 1) - U / 2
    kap = d * (1 - th * (1 - L)) - th * L
    if not kap.a > 0: return False
    m6 = cbrt(M) ** (iv.mpf(1) / 2)
    lhs1 = (e + 1) * iv.sqrt(Y); lhs2 = U / 2 * Y / m6 + b * m6
    return max(lhs1.b, lhs2.b) <= (kap * iv.sqrt(M)).a
if __name__ == '__main__':
    q, ex = int(sys.argv[1]), int(sys.argv[2]); c = F(sys.argv[3]); n = int(sys.argv[4]); T = F(sys.argv[5]); lam = F(sys.argv[6])
    r1, r2 = C1(q, ex, c, n, T), C2(q, ex, c, n, T, lam)
    print('q=%d ex=%d c=%s n=%d T=%s lam=%s: C1 %s C2 %s -> %s' % (q, ex, c, n, T, lam, r1, r2, 'PASS' if r1 and r2 else 'not certified'))
