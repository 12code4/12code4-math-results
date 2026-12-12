# hall14: conditions of Prop D3 (three minimal small values = antichain V_min, |V_min| = 3, chain partners 2v allowed,
# l <= 1 so k <= n+1) in REAL form R(n,T), 60-digit Decimal.  Same relaxations as hall13's new10.py:
# M = c n^2, sigma = sqrt(M/kmax), kmin = M/(2n-1), Lmin = 3(M/(2n-1) - 1); all in the unfavourable direction.
# Case 1 (J7): 1/T + 2/T^2 + k w^2 + 5w/T + 6/(T^2 kmin) + (kmax/2n)(1 + 1/sig + 3/(T kmin))^2 < 1
# Case 2 (Q):  (u/2)(Yh/sqrt(sig) + sqrt(Yh)) <= (1 - theta(Yh)) delta sqrt(M), u = 8, delta = 4/15, theta < 1,
#              Yh = (T kmax - Lmin)(1 + 1/sig).
# usage: new11.py c [Tlo Thi Tstep]
import sys
from decimal import Decimal as D, getcontext
from fractions import Fraction as F
getcontext().prec = 60
def dec(x): x = F(x); return D(x.numerator) / D(x.denominator)
def cbrt(x): return x ** (D(1) / D(3))
U, DELTA, EXTRA = 8, F(4, 15), 1
def params(n, c):
    n = D(n); c = dec(c); M = c * n * n
    kmax = n + EXTRA; kmin = M / (2 * n - 1); Lmin = 3 * (M / (2 * n - 1) - 1)
    sig = (M / kmax).sqrt()
    return n, M, kmax, kmin, Lmin, sig
def case1(n, c, T):
    n, M, kmax, kmin, Lmin, sig = params(n, c); T = dec(T)
    om = cbrt((1 + 1 / sig) / M)
    s = 1 / T + 2 / (T * T) + kmax * om * om + 5 * om / T + 6 / (T * T * kmin) \
        + (kmax / (2 * n)) * (1 + 1 / sig + 3 / (T * kmin)) ** 2
    return 1 - s
def case2(n, c, T):
    n, M, kmax, kmin, Lmin, sig = params(n, c); T = dec(T)
    Y = (T * kmax - Lmin) * (1 + 1 / sig)
    if Y <= 0: return D(1)
    tau = M / (2 * n)
    Psi = tau * (Y - tau) if Y >= 2 * tau else Y * Y / 4
    th = Psi / (2 * M)
    if th >= 1: return D(-1)
    lhs = D(U) / 2 * (Y / sig.sqrt() + Y.sqrt())
    rhs = (1 - th) * dec(DELTA) * M.sqrt()
    return (rhs - lhs) / M.sqrt()
def ok(n, c, T): return case1(n, c, T) > 0 and case2(n, c, T) > 0
def nR(c, T, hi=10**13):
    if not ok(hi, c, T): return None
    lo = 1
    while hi - lo > 1:
        mid = (lo + hi) // 2
        if ok(mid, c, T): hi = mid
        else: lo = mid
    return hi
def grid(Tlo, Thi, Ts):
    T = Tlo
    while T <= Thi: yield T; T += Ts
if __name__ == "__main__":
    c = F(sys.argv[1])
    Tlo, Thi, Ts = (F(sys.argv[2]), F(sys.argv[3]), F(sys.argv[4])) if len(sys.argv) > 4 else (F(3), F(6), F(1, 100))
    best = None
    for T in grid(Tlo, Thi, Ts):
        r = nR(c, T)
        if r is not None and (best is None or r < best[0]): best = (r, T)
    n0, Ts_ = best
    fails = all(not ok(n0 - 1, c, T) for T in grid(Tlo, Thi, Ts))
    spot = all(ok(x, c, Ts_) for x in (n0 + 1, n0 + 7, 2 * n0, 10 * n0, 1000 * n0))
    print('D3 c', c, 'n0', n0, 'T*', Ts_, '| n0-1 fails on whole grid:', fails, '| spot n0+1,+7,2n0,10n0,1000n0:', spot, flush=True)
