# hall17 Case 1' (J'): sup over x = k/Lambda* in (0, 1/T] of the quadratic
#  f(x) = kmax w'^2 + x + (2q-1) w' x + (P2 + q(q-1)/kmin) x^2
#         + (kmax/2n) [ a^2 - a t - b (b - t) ],  a = 1 + eta + q x/kmin, t = tau x/kmax, b = yVmin x/kmax
# must be < 1.  (gcd part bounded by Lemma G: sum_{a != b, not V-V} g y y <= tau Y (Y + 2 y_V - tau).)
from new17 import *
def yVmin(n, M, name):
    if name == 'D1': return M.sqrt()
    if name == 'D2c': return 2 * M / (2 * n - 1)
    return CONF[name]['nV'] * M / (2 * n - 1)
def coeffs(n, c, name):
    n, M, kmax, kmin, Lmin, sig, eta, om = params(n, c, name); cf = CONF[name]; q = cf['nV']
    tau = M / (2 * n); yv = yVmin(n, M, name); lam = kmax / (2 * n)
    A0 = 1 + eta; A1 = q / kmin; t1 = tau / kmax; b1 = yv / kmax
    # a^2 - a t - b^2 + b t = (A0 + A1 x)^2 - (A0 + A1 x) t1 x - b1^2 x^2 + b1 t1 x^2
    a0 = kmax * om * om + lam * A0 * A0
    a1 = 1 + (2 * q - 1) * om + lam * (2 * A0 * A1 - A0 * t1)
    a2 = dec(cf['P2']) + q * (q - 1) / kmin + lam * (A1 * A1 - A1 * t1 - b1 * b1 + b1 * t1)
    return a0, a1, a2
def case1n(n, c, name, T):
    a0, a1, a2 = coeffs(n, c, name); X = 1 / dec(T)
    cand = [a0, a0 + a1 * X + a2 * X * X]
    if a2 < 0:
        xv = -a1 / (2 * a2)
        if 0 < xv < X: cand.append(a0 + a1 * xv + a2 * xv * xv)
    return 1 - max(cand)
def okn(n, c, name, T, **kw): return case1n(n, c, name, T) > 0 and case2(n, c, name, T, **kw) > 0
def nRn(c, name, T, hi=10**14, **kw):
    if not okn(hi, c, name, T, **kw): return None
    lo = 1
    while hi - lo > 1:
        mid = (lo + hi) // 2
        if okn(mid, c, name, T, **kw): hi = mid
        else: lo = mid
    return hi
def bestn(c, name, G, **kw):
    b = None
    for T in G:
        r = nRn(c, name, T, **kw)
        if r is not None and (b is None or r < b[0]): b = (r, T)
    return b
if __name__ == "__main__":
    name = sys.argv[1]
    G = list(grid(F(sys.argv[2]), F(sys.argv[3]), F(sys.argv[4])))
    for cs in sys.argv[5:]:
        c = F(cs); n0, Ts = bestn(c, name, G)
        fails = all(not okn(n0 - 1, c, name, T) for T in G)
        spot = all(okn(x, c, name, Ts) for x in (n0 + 1, n0 + 7, 2 * n0, 10 * n0, 1000 * n0))
        print(name, 'c', c, 'n0', n0, 'T*', Ts, 'fail n0-1 all grid', fails, 'spot', spot, flush=True)
