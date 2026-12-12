# hall17: Props D1 / D2c / D2n (Thm 10) and D3 / D4 (Thm 11/12 'Dm') with the Case-2 r-bound of Lemma R' :
#   y_i >= M^(1/3)  (s_i <= y_i and s_i^2 >= beta_i = M/y_i),  so  r <= Y M^(-1/3),  Y < Lambda/(1 - M^(-1/3)).
# Case 1: unchanged (J5'/J6/J7/Jm) except omega' = min(omega, 1/(M^(1/3)-1)) and eta = min(1/sig, x/(1-x)), x = M^(-1/3).
# Case 2 (Q'): (u/2) sqrt(Yh) F(max(1, Yh/M^(1/3))) <= (1 - theta(Yh)) delta sqrt(M),  F(R) = sqrt R + 1/sqrt R,
#   Yh = (T kmax - Lmin)(1 + eta).   Optionally (u, e) replaced by sharper discrepancy constants (see notes).
# Real form: M = c n^2, sig = sqrt(M/kmax), kmin, Lmin floors removed. 60-digit Decimal.
import sys
from decimal import Decimal as D, getcontext
from fractions import Fraction as F
getcontext().prec = 60
def dec(x): x = F(x); return D(x.numerator) / D(x.denominator)
def cbrt(x): return x ** (D(1) / D(3))
# name: (kmax-n, #V-classes in Case 1 (n_V), delta_min, u, Case1 (v,w)-pair term P2 (coefficient of 1/T^2), kind)
CONF = {
 'D1':  dict(ex=1, nV=1, delta=F(1,2),  u=2, P2=F(0)),
 'D2c': dict(ex=3, nV=1, delta=F(1,2),  u=2, P2=F(0)),
 'D2n': dict(ex=3, nV=2, delta=F(1,3),  u=4, P2=F(2,3)),
 'D3':  dict(ex=1, nV=3, delta=F(4,15), u=8, P2=F(2)),
 'D4':  dict(ex=1, nV=4, delta=F(8,35), u=16, P2=F(4)),
}
def params(n, c, name):
    n = D(n); c = dec(c); M = c * n * n; cf = CONF[name]
    kmax = n + cf['ex']
    if name == 'D2c': Lmin = 2 * M / (2 * n - 1) - 1; kmin = 2 * M / (2 * n - 1)
    elif name == 'D1': Lmin = M.sqrt() - 1; kmin = M.sqrt()
    else: Lmin = cf['nV'] * (M / (2 * n - 1) - 1); kmin = M / (2 * n - 1)
    sig = (M / kmax).sqrt()
    x = 1 / cbrt(M)
    eta = min(1 / sig, x / (1 - x))
    om = min(cbrt((1 + 1 / sig) / M), 1 / (cbrt(M) - 1))
    return n, M, kmax, kmin, Lmin, sig, eta, om
def case1(n, c, name, T, old=False):
    n, M, kmax, kmin, Lmin, sig, eta, om = params(n, c, name); T = dec(T); cf = CONF[name]
    if old: eta = 1 / sig; om = cbrt((1 + 1 / sig) / M)
    q = cf['nV']   # V classes in Case 1: D1, D2c: 1; D2n: 2; Dm: m
    # ordered unit pairs (r+q)(r+q-1) = r^2 + (2q-1) r + q(q-1)
    s = 1 / T + dec(cf['P2']) / (T * T) + kmax * om * om + (2 * q - 1) * om / T + q * (q - 1) / (T * T * kmin) \
        + (kmax / (2 * n)) * (1 + eta + q / (T * kmin)) ** 2
    return 1 - s
def theta(Y, M, n):
    tau = M / (2 * n)
    return tau * (Y - tau) / (2 * M) if Y >= 2 * tau else Y * Y / (8 * M)
def case2(n, c, name, T, old=False, u=None, delta=None):
    n, M, kmax, kmin, Lmin, sig, eta, om = params(n, c, name); T = dec(T); cf = CONF[name]
    u = dec(cf['u'] if u is None else u); delta = dec(cf['delta'] if delta is None else delta)
    if old: eta = 1 / sig
    Y = (T * kmax - Lmin) * (1 + eta)
    if Y <= 0: return D(1)
    th = theta(Y, M, n)
    if th >= 1: return D(-1)
    if old:
        lhs = u / 2 * (Y / sig.sqrt() + Y.sqrt())
    else:
        R = max(D(1), Y / cbrt(M))
        lhs = u / 2 * Y.sqrt() * (R.sqrt() + 1 / R.sqrt())
    rhs = (1 - th) * delta * M.sqrt()
    return (rhs - lhs) / M.sqrt()
def ok(n, c, name, T, **kw):
    old = kw.get('old', False)
    return case1(n, c, name, T, old) > 0 and case2(n, c, name, T, **kw) > 0
def nR(c, name, T, hi=10**14, **kw):
    if not ok(hi, c, name, T, **kw): return None
    lo = 1
    while hi - lo > 1:
        mid = (lo + hi) // 2
        if ok(mid, c, name, T, **kw): hi = mid
        else: lo = mid
    return hi
def grid(lo, hi, st):
    T = F(lo)
    while T <= hi: yield T; T += F(st)
def best(c, name, G, **kw):
    b = None
    for T in G:
        r = nR(c, name, T, **kw)
        if r is not None and (b is None or r < b[0]): b = (r, T)
    return b
if __name__ == "__main__":
    name = sys.argv[1]
    G = list(grid(F(sys.argv[2]), F(sys.argv[3]), F(sys.argv[4])))
    for cs in sys.argv[5:]:
        c = F(cs)
        b_old = best(c, name, G, old=True)
        b = best(c, name, G)
        n0, Ts = b
        fails = all(not ok(n0 - 1, c, name, T) for T in G)
        spot = all(ok(x, c, name, Ts) for x in (n0 + 1, n0 + 7, 2 * n0, 10 * n0, 1000 * n0))
        print(name, 'c', c, 'old', b_old, 'new n0', n0, 'T*', Ts, 'fail n0-1 all grid', fails, 'spot', spot, flush=True)
