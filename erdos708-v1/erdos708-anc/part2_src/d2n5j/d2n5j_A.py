# Checker A for row D2n5J (note.md): new joint Case 1 (C1J, note section 3) + the unchanged hybrid Case 2 of S23
# (C2h, Theorem 10 note 4.2 / d18.py), in exact rational interval arithmetic (ia.py).  One core, no multiprocessing.
#
#   C1J(n, c, T): with M0 = c n^2, kmax = n + 3, sigma = sqrt(M0/kmax), X = M0^(-1/3),
#       eta = min(1/sigma, X/(1-X)), om = min(((1+1/sigma)/M0)^(1/3), 1/(M0^(1/3)-1)), A = 1 + eta, nu = min(om, A X),
#       tau = M0/(2n), ym = 2 M0/(2n-1), d = ym - 2, klo = max(8 M0/(5(2n-1)) - 2, M0/(2n-1)),
#       Phi0 = nu^2 + A^2/(2n),
#       Phi1 = 1 + 3 nu - 2 d nu^2 + (A (2 ym - tau) - 2 d A^2)/(2n),
#       Phi2 = d^2 nu^2 - 3 nu d + 2 + (A^2 d^2 - A d (2 ym - tau) + (4/5) n ym)/(2n),
#       for k in {klo, kmax}:  sup_{0 <= x <= 1/T} k Phi0 + Phi1 x + (Phi2/k) x^2 < 1.     (requires c >= 8/15)
#   C2h(n, c, T, lam): S23's hybrid Case 2 for D2n (q = 2, delta = 1/3, u = 4, e = 3), real form M = c n^2.
#
# usage: d2n5j_A.py sweep c NLO NHI      per-n sweep: for each n the least grid T with C1J, then C2h at that T
#        d2n5j_A.py fail c n             certify that every grid point (T, lam) fails at n
#        d2n5j_A.py at c n T lam         evaluate both conditions at one point
import sys
from fractions import Fraction as F
from ia import I, imin, imax, lt, le, AND, qsup_lt1, Psi
TG = [F(i, 100) for i in range(120, 401)]
LAMS = [F(i, 4) for i in range(5)]
_cache = {}
def params(n, c):
    key = (n, c)
    if key in _cache: return _cache[key]
    n = F(n); M = I(c * n * n); kmax = n + 3
    sig = (M / kmax).sqrt(); M3 = M.root(3); X = 1 / M3
    eta = imin(1 / sig, X / (1 - X)); om = imin(((1 + 1 / sig) / M).root(3), 1 / (M3 - 1))
    A = 1 + eta; nu = imin(om, A * X)
    r = dict(n=n, M=M, kmax=kmax, sig=sig, M3=M3, X=X, eta=eta, om=om, A=A, nu=nu)
    _cache[key] = r
    return r
def c1j_coeffs(n, c):
    p = params(n, c); n = p['n']; A = p['A']; nu = p['nu']
    M0 = c * n * n; tau = M0 / (2 * n); ym = 2 * M0 / (2 * n - 1); d = ym - 2
    klo = max(F(8, 5) * M0 / (2 * n - 1) - 2, M0 / (2 * n - 1))
    Phi0 = nu * nu + A * A / (2 * n)
    Phi1 = 1 + 3 * nu - 2 * d * nu * nu + (A * (2 * ym - tau) - 2 * d * A * A) / (2 * n)
    Phi2 = d * d * nu * nu - 3 * nu * d + 2 + (A * A * d * d - A * d * (2 * ym - tau) + F(4, 5) * n * ym) / (2 * n)
    return Phi0, Phi1, Phi2, klo, p['kmax']
def C1J(n, c, T):
    assert c >= F(8, 15)
    Phi0, Phi1, Phi2, klo, kmax = c1j_coeffs(n, c)
    res = []
    for k in ([klo, kmax] if klo < kmax else [kmax]):
        res.append(qsup_lt1(k * Phi0, Phi1, Phi2 / k, 1 / F(T)))
    return AND(*res)
def C2h(n, c, T, lam):
    p = params(n, c); n = p['n']; M = p['M']; kmax = p['kmax']; eta = p['eta']
    q, delta, u, e = 2, F(1, 3), 4, 3
    kmin = M / (2 * n - 1); Lmin = q * (kmin - 1)
    Lup = I(F(4 * kmax, 3))
    if Lmin.lo >= Lup.hi: return True
    assert Lmin.hi < Lup.lo
    Yh = (T * kmax - Lmin) * (1 + eta)
    if Yh.hi <= 0: return True
    tau = M / (2 * n)
    lam = F(lam); dl = lam + (1 - lam) * delta; rho = lam / dl
    U = lam + (1 - lam) * u; E = lam * (1 + q) + (1 - lam) * (e + 1); b = E - U / 2
    Z = lambda y: (T * kmax - y + 2) * (1 + eta) + 2 * rho * y
    Zh = imax(Z(M / n), Z(I(F(5, 4) * (kmax + 2))))
    kap = dl * (1 - Psi(Zh, tau) / (2 * M))
    if kap.hi <= 0: return False
    m6 = M.root(6)
    lhs = imax(E * Yh.sqrt(), U / 2 * Yh / m6 + b * m6)
    return AND(lt(I(0), kap), le(lhs, kap * M.sqrt()))
def least_T(n, c):
    # least grid T with C1J certified True (C1J is monotone in T: the sup runs over [0, 1/T]); None if none
    if C1J(n, c, TG[-1]) is not True: return None
    lo, hi = -1, len(TG) - 1
    while hi - lo > 1:
        mid = (lo + hi) // 2
        if C1J(n, c, TG[mid]) is True: hi = mid
        else: lo = mid
    return hi
def passes(n, c):
    i = least_T(n, c)
    if i is None: return None
    for j in range(i, min(i + 3, len(TG))):     # C2h is monotone decreasing in T; a few T above the least are tried
        for lam in reversed(LAMS):
            if C2h(n, c, TG[j], lam) is True: return (TG[j], lam)
    return None
def certify_fail(n, c):
    bad = []
    for T in TG:
        a = C1J(n, c, T)
        if a is False: continue
        for lam in LAMS:
            r = AND(a, C2h(n, c, T, lam))
            if r is not False: bad.append((T, lam, r))
    return bad
def tail(c, N1, T, lam):
    # note.md section 5: one inequality covering every n >= N1 (and every M >= c n^2) for C1J, plus C2h at N1
    # (C2h is monotone in n for fixed (T, lam), T > 17/12: S23 note 4.5).
    p = params(N1, c); N = F(N1); A = p['A']; nu = p['nu']
    psi1 = 2 * c * N / (2 * N - 1)
    alpha = N * nu * nu + A * A / 2
    beta = 1 + 3 * nu + 2 * A * A / N - c / 4
    Gam = psi1 * psi1 * N * nu * nu + 2 / N + (c - 2 / N) * c * (A - F(3, 2)) / 2 + F(2, 5) * psi1
    klo, kmx = F(4, 5) * c - 2 / N, 1 + 3 / N
    assert A.hi < F(3, 2) and klo > 0 and T > F(17, 12)
    c1 = AND(*[qsup_lt1(k * alpha, beta, Gam / k, 1 / F(T)) for k in (klo, kmx)])
    return c1, C2h(N1, c, T, lam), (alpha, beta, Gam)
if __name__ == '__main__':
    mode = sys.argv[1]; c = F(sys.argv[2])
    if mode == 'sweep':
        lo, hi = int(sys.argv[3]), int(sys.argv[4]); lastfail = None; first = None
        for n in range(lo, hi + 1):
            r = passes(n, c)
            if r is None: lastfail = n
            elif first is None: first = (n, r)
            if n % 250 == 0: print('  n=%d lastfail=%s' % (n, lastfail), flush=True)
        print('sweep c=%s n=%d..%d: last n without a certified pass = %s; first pass %s' % (sys.argv[2], lo, hi, lastfail, first), flush=True)
    elif mode == 'fail':
        n = int(sys.argv[3]); bad = certify_fail(n, c)
        print('c=%s n=%d: %d grid points (T in 1.20..4.00 step 0.01) x 5 lam; not certified FALSE: %s'
              % (sys.argv[2], n, len(TG) * len(LAMS), bad if bad else 'none (all certified FALSE)'), flush=True)
    elif mode == 'tail':
        N1 = int(sys.argv[3]); best = None
        for T in TG:
            if T <= F(17, 12): continue
            for lam in reversed(LAMS):
                c1, c2, co = tail(c, N1, T, lam)
                if c1 is True and c2 is True: best = (T, lam, co); break
            if best: break
        print('tail c=%s N1=%d: first grid (T, lam) with the tail inequality and C2h(N1) certified: %s' % (sys.argv[2], N1, best), flush=True)
    elif mode == 'at':
        n = int(sys.argv[3]); T = F(sys.argv[4]); lam = F(sys.argv[5])
        print('c=%s n=%d T=%s lam=%s: C1J=%s C2h=%s' % (sys.argv[2], n, T, lam, C1J(n, c, T), C2h(n, c, T, lam)))
