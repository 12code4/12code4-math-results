# hall13: conditions of Props D1 / D2c / D2n (density-weighted Case 2 + Case 1 Cauchy-Schwarz) in REAL form R(n,T).
# R(n,T) uses M = c n^2 and the relaxations sigma = sqrt(M/kmax), kmin, Lmin below; every relaxation is in the
# unfavourable direction, R is increasing in M and decreasing in n (notes §4), so {n : R(n,T)} is upward closed.
# 60-digit Decimal throughout.  usage: new10.py c [Tlo Thi Tstep]
import sys
from decimal import Decimal as D, getcontext
from fractions import Fraction as F
getcontext().prec = 60
def dec(x): x = F(x); return D(x.numerator) / D(x.denominator)
def cbrt(x): return x ** (D(1) / D(3))
CONF = {  # name: (extra k over n, number of moduli, delta, unit per pair, class error, Case-1 (v,w) term)
    'D2n': (3, 2, F(1, 3), 4, 3, True),   # two small values, v does not divide w
    'D2c': (3, 1, F(1, 2), 2, 1, False),  # two small values, v | w (U_V = S(v))
    'D1':  (1, 1, F(1, 2), 2, 1, False),  # one small value with v^2 <= M
    'D1b': (0, 1, F(1, 2), 2, 1, False),  # one small value with v^2 > M (alternative to XV5)
}
def params(n, c, name):
    n = D(n); c = dec(c); M = c * n * n
    ex = CONF[name][0]; kmax = n + ex
    if name == 'D2n':   Lmin = 2 * (M / (2 * n - 1) - 1); kmin = M / (2 * n - 1)
    elif name == 'D2c': Lmin = 2 * M / (2 * n - 1) - 1; kmin = 2 * M / (2 * n - 1)
    elif name == 'D1':  Lmin = M.sqrt() - 1; kmin = M.sqrt()
    else:               Lmin = M / (2 * n - 1) - 1; kmin = M / (2 * n - 1)
    sig = (M / kmax).sqrt()
    return n, M, kmax, kmin, Lmin, sig
def case1(n, c, name, T):
    n, M, kmax, kmin, Lmin, sig = params(n, c, name); T = dec(T)
    om = cbrt((1 + 1 / sig) / M)
    if CONF[name][5]:
        s = 1 / T + D(2) / (3 * T * T) + kmax * om * om + 3 * om / T + 2 / (T * T * kmin) \
            + (kmax / (2 * n)) * (1 + 1 / sig + 2 / (T * kmin)) ** 2
    else:
        s = 1 / T + kmax * om * om + om / T + (kmax / (2 * n)) * (1 + 1 / sig + 1 / (T * kmin)) ** 2
    return 1 - s            # need > 0
def case2(n, c, name, T):
    n, M, kmax, kmin, Lmin, sig = params(n, c, name); T = dec(T)
    _, nm, delta, unit, err, _ = CONF[name]
    Y = (T * kmax - Lmin) * (1 + 1 / sig)
    if Y <= 0: return D(1)
    tau = M / (2 * n)
    Psi = tau * (Y - tau) if Y >= 2 * tau else Y * Y / 4
    th = Psi / (2 * M)
    if th >= 1: return D(-1)
    a = D(unit) / 2         # units: unit*r(r-1)/2 ; errors <= (err+1) r ; need a r^2 + (err+1-a) r <= (1-th) delta Sum s
    # sufficient: a*(sqrt r + 1/sqrt r) <= (1-th) delta sqrt(M/Y) when err+1-a <= a  (true for all configs)
    lhs = a * (Y / sig.sqrt() + Y.sqrt())
    rhs = (1 - th) * dec(delta) * M.sqrt()
    return (rhs - lhs) / M.sqrt()
def ok(n, c, name, T): return case1(n, c, name, T) > 0 and case2(n, c, name, T) > 0
def nR(c, name, T, hi=10**12):
    if not ok(hi, c, name, T): return None
    lo = 1
    while hi - lo > 1:
        mid = (lo + hi) // 2
        if ok(mid, c, name, T): hi = mid
        else: lo = mid
    return hi
if __name__ == "__main__":
    c = F(sys.argv[1])
    Tlo, Thi, Ts = (F(sys.argv[2]), F(sys.argv[3]), F(sys.argv[4])) if len(sys.argv) > 4 else (F(2), F(4), F(1, 100))
    for name in CONF:
        best = None; T = Tlo
        while T <= Thi:
            r = nR(c, name, T)
            if r is not None and (best is None or r < best[0]): best = (r, T)
            T += Ts
        print(name, 'c', c, 'best n0', best, flush=True)
