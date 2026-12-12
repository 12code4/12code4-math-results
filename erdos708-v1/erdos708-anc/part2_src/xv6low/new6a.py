# Checker A for Prop XV7 (notes/xv6-lower-claude-2026-12-04.md): conditions (C1C) and (C2P) of §4 and §5, in the
# expanded coefficient form, exact rational interval arithmetic (ia6.py).  Real form M0 = c n^2.
#   (C1C)  (Zc) (T - 1)(1 - om') >= 1, and  max over t in {tau, m0}, k in {y_m, n}, x in [0, 1/T] of
#          f_t(x, k) = k P0 + P1 x + P2 x^2 / k  < 1,   with  A = 1 + eta,  m0 = M^(1/3),  y_m = M/(2n-1),  d = y_m - 1,
#          P0 = A^2/t^2 + A^2 t/M,  P1 = 1 - 2dA^2/t^2 + A/t + A t (2y_m - t - 2dA)/M,
#          P2 = A^2 d^2/t^2 - A d/t + A d t (A d - 2 y_m + t)/M.
#   (C2P)  [L_min >= n - 1: no violator]  else, with Yh, Zh, theta, kappa as in S23 (XV-C2):
#          (i) theta < 1;  (ii) 2 sqrt(min(tau, Yh)) <= kappa sqrt(M);  (iii) u_lo = M^(1/6) <= u_hi = sqrt(min(tau, Yh/2));
#          (iv) with u1 = max(u_lo, min(u_hi, sqrt(3 Zh/10))): G(u_lo) >= 0, G(u1) >= 0 and, if u1 < u_hi,
#               Gt(u1) >= 0, Gt(u_hi) >= 0;  (v) if tau <= Yh/2: Gt(sqrt tau) >= 0,
#          G(u)  = dl [sqrt(M) u - Zh u^3/(2 sqrt M) + u^5/(2 sqrt M)] - (U/2) Yh - b u^2,
#          Gt(u) = kappa sqrt(M) u - (U/2) Yh - b u^2.
# Grid: T = 1.10 .. 4.00 step 0.01, lam in {0, 1/4, 1/2, 3/4, 1} (as S23).
# usage: new6a.py sweep c nlo nhi      -> every n in [nlo, nhi]: certified PASS with some grid (T, lam)?  lists failures
#        new6a.py fail c n             -> certify FALSE at n for all 1455 grid points (reports the failing parts)
#        new6a.py pass c n T lam       -> certify one point
import sys
from fractions import Fraction as Fr
sys.dont_write_bytecode = True
from ia6 import Iv, imin, imax, less, leq, all3, Psi

TGRID = [Fr(i, 100) for i in range(110, 401)]
LAMS = [Fr(1), Fr(3, 4), Fr(1, 2), Fr(1, 4), Fr(0)]

class Base:
    def __init__(s, n, c):
        s.n = n = Fr(n); s.c = c = Fr(c)
        s.Mr = c * n * n; s.M = M = Iv(s.Mr)
        sig = (M / n).sqrt(); s.M3 = M3 = M.root(3); X = 1 / M3
        s.eta = imin(1 / sig, X / (1 - X))
        s.om = imin(((1 + 1 / sig) / M).root(3), 1 / (M3 - 1))
        s.tau = c * n / 2                                   # exact
        s.ym = s.Mr / (2 * n - 1)                           # exact
        s.sM = M.sqrt(); s.M6 = M3.sqrt()

def qmax(a0, a1, a2, X):          # exact max of a0 + a1 x + a2 x^2 on [0, X] (rational coefficients)
    v = [a0, a0 + a1 * X + a2 * X * X]
    if a2 < 0:
        xv = -a1 / (2 * a2)
        if 0 < xv < X:
            v.append(a0 + a1 * xv + a2 * xv * xv)
    return max(v)

def C1(B, T, info=False):
    T = Fr(T); n = B.n; A = 1 + B.eta; ym = B.ym; d = ym - 1; M = B.M
    zc = leq(1, (T - 1) * (1 - B.om))
    side = all3(leq(B.M3, d), leq(A, 2))          # (S): m0 <= y_m - 1 and A <= 2 (used for monotonicity in M)
    zc = all3(zc, side)
    X = 1 / T
    res = []
    up_all = True; dn_any = False; worst = None
    for t in (Iv(B.tau), B.M3):
        P0 = A * A / (t * t) + A * A * t / M
        P1 = 1 - 2 * d * A * A / (t * t) + A / t + A * t * (2 * ym - t - 2 * d * A) / M
        P2 = A * A * d * d / (t * t) - A * d / t + A * d * t * (A * d - 2 * ym + t) / M
        for k in (ym, n):
            up = qmax(k * P0.hi, P1.hi, P2.hi / k, X)
            dn = qmax(k * P0.lo, P1.lo, P2.lo / k, X)
            if worst is None or up > worst: worst = up
            if not up < 1: up_all = False
            if dn >= 1: dn_any = True
    sup = True if up_all else (False if dn_any else None)
    r = all3(zc, sup)
    return (r, zc, sup, worst) if info else r

def C2(B, T, lam, info=False):
    T = Fr(T); lam = Fr(lam); n = B.n; M = B.M; tau = B.tau; eta = B.eta
    Lmin = Iv(B.ym - 1)
    if Lmin.lo >= n - 1:
        return (True, 'Lmin>=n-1') if info else True
    dl = (1 + lam) / 2; rho = lam / dl; U = 2 - lam; b = 1 + lam / 2; E = 2
    Yh = (T * n - Lmin) * (1 + eta)
    Zf = lambda L: (T * n - L) * (1 + eta) + 2 * rho * (L + 1)
    Zh = imax(Zf(Lmin), Zf(Iv(n - 1)))
    th = Psi(Zh, tau) / (2 * M)
    kap = dl * (1 - th)
    sM = B.sM
    parts = {}
    parts['i'] = less(th, 1)
    if parts['i'] is False:
        return (False, parts) if info else False
    parts['ii'] = leq(E * imin(Iv(tau), Yh).sqrt(), kap * sM)
    ulo = B.M6; uhi = imin(Iv(tau), Yh / 2).sqrt()
    parts['iii'] = leq(ulo, uhi)
    G = lambda u: dl * (sM * u - Zh * u ** 3 / (2 * sM) + u ** 5 / (2 * sM)) - U / 2 * Yh - b * u * u
    Gt = lambda u: kap * sM * u - U / 2 * Yh - b * u * u
    if parts['iii'] is False:
        return (False, parts) if info else False
    u1 = imax(ulo, imin(uhi, (3 * Zh / 10).sqrt()))
    parts['iv_Glo'] = leq(0, G(ulo))
    parts['iv_Gu1'] = leq(0, G(u1))
    split = less(u1, uhi)                 # True: split; False: u1 = u_hi; None: undecided -> require both
    if split is False:
        parts['iv_Gt'] = True
    else:
        parts['iv_Gt'] = all3(leq(0, Gt(u1)), leq(0, Gt(uhi)))
        if split is None and parts['iv_Gt'] is False:
            parts['iv_Gt'] = None         # cannot certify falsity of the coded condition here
    vcase = leq(Iv(tau), Yh / 2)
    if vcase is False:
        parts['v'] = True
    else:
        g = leq(0, Gt(Iv(tau).sqrt()))
        parts['v'] = g if vcase is True else (True if g is True else None)
    r = all3(*parts.values())
    return (r, parts) if info else r

def ok(n, c, T, lam):
    B = Base(n, c)
    return all3(C1(B, T), C2(B, T, lam))

def least_T_C1(B):
    lo, hi = -1, len(TGRID) - 1
    if C1(B, TGRID[hi]) is not True: return None
    while hi - lo > 1:
        mid = (lo + hi) // 2
        if C1(B, TGRID[mid]) is True: hi = mid
        else: lo = mid
    return hi

def certify_n(n, c):
    B = Base(n, c); i = least_T_C1(B)
    if i is None: return None
    for j in range(i, min(i + 3, len(TGRID))):    # C2P is monotone in T; try the least T and two above for safety
        for lam in LAMS:
            if C2(B, TGRID[j], lam) is True: return (TGRID[j], lam)
    return None

def fail_all(n, c):
    B = Base(n, c); cnt = {}; und = 0; passes = 0
    for T in TGRID:
        r1, zc, sup, _ = C1(B, T, info=True)
        for lam in LAMS:
            if r1 is False:
                key = 'C1(' + ('Zc' if zc is False else 'sup') + ')'; cnt[key] = cnt.get(key, 0) + 1; continue
            r2, parts = C2(B, T, lam, info=True)
            if r2 is False:
                bad = [k for k, v in parts.items() if v is False]
                key = 'C2(' + ','.join(bad) + ')'; cnt[key] = cnt.get(key, 0) + 1
            elif r1 is True and r2 is True: passes += 1
            else: und += 1
    return passes, und, cnt

if __name__ == '__main__':
    cmd = sys.argv[1]; c = Fr(sys.argv[2])
    if cmd == 'sweep':
        nlo, nhi = int(sys.argv[3]), int(sys.argv[4]); bad = []
        for n in range(nlo, nhi + 1):
            r = certify_n(n, c)
            if r is None: bad.append(n)
        last = max(bad) if bad else None
        print('A sweep c=%s n in [%d, %d]: no certified pass at %s; every n in [%s, %d] certified PASS'
              % (sys.argv[2], nlo, nhi, bad if len(bad) <= 12 else (bad[:5], '...', bad[-5:]), (last + 1) if last else nlo, nhi), flush=True)
        if last is not None:
            r = certify_n(last + 1, c)
            print('   n0 = %d with (T, lam) = %s' % (last + 1, r), flush=True)
    elif cmd == 'fail':
        n = int(sys.argv[3]); passes, und, cnt = fail_all(n, c)
        print('A fail c=%s n=%d: grid points certified TRUE %d, undecided %d, certified FALSE by part %s (total %d of %d)'
              % (sys.argv[2], n, passes, und, cnt, sum(cnt.values()), len(TGRID) * len(LAMS)), flush=True)
    elif cmd == 'pass':
        n = int(sys.argv[3]); T = Fr(sys.argv[4]); lam = Fr(sys.argv[5]); B = Base(n, c)
        print('A pass c=%s n=%d T=%s lam=%s: C1 %s, C2 %s' % (sys.argv[2], n, T, lam, C1(B, T, info=True), C2(B, T, lam, info=True)))
