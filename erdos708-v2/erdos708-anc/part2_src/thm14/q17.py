# hall17 Case 2'' (Q_lam): for lam in [0,1], with U = lam + (1-lam) u, kappa = delta(1 - theta(1-lam)) - theta lam > 0,
#   max( e+1 , (U/2) sqrt(R) + (e+1-U/2)/sqrt(R) ) * sqrt(Yh) <= kappa sqrt(M),   R = max(1, Yh / M^(1/3)),
#   Yh = (T kmax - Lmin)(1 + eta).  (lam = 0 is (Q') of new17.case2.)
from c1new import *
ERR = {'D1': 1, 'D2c': 1, 'D2n': 3, 'D3': 7, 'D4': 15}
def case2l(n, c, name, T, lam):
    n, M, kmax, kmin, Lmin, sig, eta, om = params(n, c, name); T = dec(T); cf = CONF[name]
    u = dec(cf['u']); delta = dec(cf['delta']); e = dec(ERR[name]); lam = dec(lam)
    Y = (T * kmax - Lmin) * (1 + eta)
    if Y <= 0: return D(1)
    th = theta(Y, M, n)
    kap = delta * (1 - th * (1 - lam)) - th * lam
    if kap <= 0: return D(-1)
    U = lam + (1 - lam) * u
    R = max(D(1), Y / cbrt(M))
    f = max(e + 1, U / 2 * R.sqrt() + (e + 1 - U / 2) / R.sqrt())
    return (kap * M.sqrt() - f * Y.sqrt()) / M.sqrt()
LAMS = [F(i, 4) for i in range(5)]
def okq(n, c, name, T, lam): return case1n(n, c, name, T) > 0 and case2l(n, c, name, T, lam) > 0
def nRq(c, name, T, lam, hi=10**14):
    if not okq(hi, c, name, T, lam): return None
    lo = 1
    while hi - lo > 1:
        mid = (lo + hi) // 2
        if okq(mid, c, name, T, lam): hi = mid
        else: lo = mid
    return hi
if __name__ == "__main__":
    name = sys.argv[1]
    G = list(grid(F(sys.argv[2]), F(sys.argv[3]), F(sys.argv[4])))
    for cs in sys.argv[5:]:
        c = F(cs); b = None
        for lam in LAMS:
            for T in G:
                r = nRq(c, name, T, lam)
                if r is not None and (b is None or r < b[0]): b = (r, T, lam)
        n0, Ts, ls = b
        fails = all(not okq(n0 - 1, c, name, T, lam) for T in G for lam in LAMS)
        spot = all(okq(x, c, name, Ts, ls) for x in (n0 + 1, n0 + 7, 2 * n0, 10 * n0, 1000 * n0))
        print(name, 'c', c, 'n0', n0, 'T*', Ts, 'lam*', ls, 'fail n0-1 all (T,lam)', fails, 'spot', spot, flush=True)
