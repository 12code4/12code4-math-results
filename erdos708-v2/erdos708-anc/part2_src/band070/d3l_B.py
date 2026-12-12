# band070 checker B for row D3L, written from the statement of (C1L), (C2L) in the note (section 4), not from d3l_A.py.
# mpmath interval arithmetic (iv, 30 digits, directed rounding), at single n with M0 = c n^2 exactly.
# Case 1 in the unexpanded form k*Phi_t(x/k) with bisection in x; Case 2: every sub-condition, G >= 0 by naive
# interval bisection in u (no mean-value form, no concavity).
# usage: d3l_B.py pass c n T lam   |   d3l_B.py fail c n   |   d3l_B.py sample c n_lo n_hi count seed   (pass at A's point)
import sys, time, random
from fractions import Fraction as F
from mpmath import iv
iv.dps = 30
PIECES = 16
import os
# row constants (note section 4, table of rows): q, (delta_min, u, e), k_max - n, V-V term of the m0-branch c_V (k + kappa) xi^2,
# tau-branch V-V coefficient, y_V cap ycap (k + kappa), k_lo = k1 y_o - k0 (or sqrt M), y_m = q y_o (or sqrt M)
ROWS = {'D3L': (3, F(4, 15), 8, 7, 1, F(4, 3), 5, F(4, 5), F(5, 3), (F(8, 3), 6), 3),
        'D2nL': (2, F(1, 3), 4, 3, 3, F(1, 2), 2, F(2, 5), F(5, 4), (F(2), 2), 2),
        'D2cL': (1, F(1, 2), 2, 1, 3, F(0), 0, F(0), F(1), (F(2), 0), 2),
        'D1L': (1, F(1, 2), 2, 1, 1, F(0), 0, F(0), F(1), None, 'sqrt')}
RN = os.environ.get('ROW', 'D3L')
Q, DM, UQ, EQ, KEX, CV, KAP, VVT, YCAP, KC, YMQ = ROWS[RN]
TG = [F(i, 100) for i in range(150, 451)]; LAMS = [F(i, 8) for i in range(9)]

def q(x): return iv.mpf(x.numerator) / x.denominator if isinstance(x, F) else iv.mpf(x)
def cb(x): return iv.exp(iv.log(x) / 3)
def lo(x): return x.a
def hi(x): return x.b
def mn(a, b): return iv.mpf([min(lo(a), lo(b)), min(hi(a), hi(b))])
def mx(a, b): return iv.mpf([max(lo(a), lo(b)), max(hi(a), hi(b))])

class Row:
    def __init__(s, c, n):
        s.n = n; s.M = q(c * n * n); s.kmax = iv.mpf(n + KEX)
        sig = iv.sqrt(s.M / s.kmax); X = 1 / cb(s.M)
        s.A = 1 + mn(1 / sig, X / (1 - X))
        s.tau = s.M / (2 * n); s.yo = s.M / (2 * n - 1); s.m0 = cb(s.M)
        s.ym = iv.sqrt(s.M) if YMQ == 'sqrt' else YMQ * s.yo; s.d = s.ym - Q
        s.klo = s.ym if KC is None else mx(q(KC[0]) * s.yo - KC[1], s.yo); s.c = c

    # ---- Case 1: F_t(x, k) = k Phi_t(x/k)
    def Phi(s, t, xi, k):
        A, d, ym, M = s.A, s.d, s.ym, s.M
        w = 1 - d * xi
        val = xi + A * A * w * w / (t * t) + (2 * Q - 1) * A * w * xi / t + Q * (Q - 1) * xi * xi + A * w * t * (A * w + (2 * ym - t) * xi) / M
        if t is s.tau: val += q(VVT) * ym * xi * xi
        else: val += q(CV) * (k + KAP) * xi * xi
        return val
    def case1(s, T, cert=False):
        cmin = {3: F(16, 25), 2: F(8, 15), 1: F(0)}[Q]       # tau-branch monotone in y_V (note 4.3)
        side = hi(s.m0) <= lo(s.d) and hi(s.A) <= 2 and s.c >= cmin
        if not cert and not side: return False
        X = 1 / q(T)
        for t in (s.tau, s.m0):
            for k in (s.klo, s.kmax):
                if cert:   # look for a certified violation at sample points x in (0, 1/T]
                    for i in range(1, 65):
                        x = iv.mpf(lo(X)) * i / 64
                        if lo(k * s.Phi(t, x / k, k)) >= 1: return True
                    continue
                stack = [(iv.mpf(0), iv.mpf(hi(X)))]; cnt = 0
                while stack:
                    a, b = stack.pop(); cnt += 1
                    if cnt > 20000: return False
                    x = iv.mpf([lo(a), hi(b)])
                    if hi(k * s.Phi(t, x / k, k)) < 1: continue
                    m = (a + b) / 2; m = iv.mpf(lo(m))
                    if lo(k * s.Phi(t, m / k, k)) >= 1: return False
                    stack += [(a, m), (m, b)]
        return False if cert else True

    # ---- Case 2
    def case2(s, T, lam, cert=False):
        M, tau, m0, A, kmax = s.M, s.tau, s.m0, s.A, s.kmax
        lam = q(lam); dl = lam + (1 - lam) * q(DM); rho = lam / dl
        E = (Q + 1) * lam + (EQ + 1) * (1 - lam); U = lam + UQ * (1 - lam); b = E - U / 2
        T = q(T); ymax = mn(q(YCAP) * (kmax + KAP), T * kmax + Q); ym = s.ym; sM = iv.sqrt(M)
        Yb = lambda y: A * (T * kmax + Q - y)
        Zb = lambda y: Yb(y) + 2 * rho * y
        Psi = lambda Z: Z * Z / 4 - iv.mpf([max(0, lo(Z / 2 - tau)), max(0, hi(Z / 2 - tau))]) ** 2
        G = lambda u, Y, Z: dl * (sM * u - Z * u ** 3 / (2 * sM) + u ** 5 / (2 * sM)) - U / 2 * Y - b * u * u
        for j in range(PIECES):
            ya = ym + (ymax - ym) * j / PIECES; yb = ym + (ymax - ym) * (j + 1) / PIECES; Ya = Yb(ya)
            if hi(Ya) <= lo(m0) and not cert: continue
            if cert and hi(Ya) <= hi(m0): continue
            th = Psi(mx(Zb(ya), Zb(yb))) / (2 * M)
            if cert and lo(th) >= 1: return True
            if not cert and not hi(th) < 1: return False
            yh = mn(tau, Ya); v1 = dl * iv.sqrt(M / yh) * (1 - rho * yh * yb / M)
            if cert and hi(v1) < lo(E): return True
            if not cert and not lo(v1) >= hi(E): return False
            uh2 = mn(tau, Ya / 2)
            if (not cert and hi(uh2) >= lo(m0)) or (cert and lo(uh2) > hi(m0)):
                ua = iv.mpf(lo(iv.sqrt(m0))); ub = iv.mpf(hi(iv.sqrt(uh2)) if not cert else lo(iv.sqrt(uh2)))
                for y in (ya, yb):
                    Y, Z = Yb(y), Zb(y)
                    if cert:
                        for i in range(1, 200):
                            u = iv.mpf(hi(iv.sqrt(m0))) + (ub - iv.mpf(hi(iv.sqrt(m0)))) * i / 200; u = iv.mpf(lo(u))
                            if hi(G(u, Y, Z)) < 0: return True
                        continue
                    stack = [(ua, ub)]; cnt = 0
                    while stack:
                        a, bb = stack.pop(); cnt += 1
                        if cnt > 200000: return False
                        if lo(G(iv.mpf([lo(a), hi(bb)]), Y, Z)) >= 0: continue
                        m = iv.mpf(lo((a + bb) / 2))
                        if hi(G(m, Y, Z)) < 0: return False
                        stack += [(a, m), (m, bb)]
            vneed = (hi(Ya / 2) >= lo(tau)) if not cert else (lo(Ya / 2) >= hi(tau))
            if vneed:
                for y in (ya, yb):
                    gt = dl * (1 - Psi(Zb(y)) / (2 * M)) * sM * iv.sqrt(tau) - U / 2 * Yb(y) - b * tau
                    if cert and hi(gt) < 0: return True
                    if not cert and not lo(gt) >= 0: return False
        return False if cert else True

def check(c, n, T, lam):
    r = Row(c, n); return r.case1(T) and r.case2(T, lam)

if __name__ == '__main__':
    mode = sys.argv[1]; c = F(sys.argv[2]); t0 = time.time()
    if mode == 'pass':
        n, T, lam = int(sys.argv[3]), F(sys.argv[4]), F(sys.argv[5])
        print(RN + ' checker B  c=%s n=%d (T, lam)=(%s, %s): %s; %.1f s' % (c, n, T, lam,
              'certified PASS' if check(c, n, T, lam) else 'not certified', time.time() - t0))
    elif mode == 'fail':
        n = int(sys.argv[3]); r = Row(c, n); bad = []
        for T in TG:
            if r.case1(T, cert=True): continue
            for lam in LAMS:
                if not r.case2(T, lam, cert=True): bad.append((str(T), str(lam)))
        print(RN + ' checker B  c=%s n=%d: grid points not certified failing: %s; %.0f s' % (c, n, bad or 'none -> certified FAIL at every grid point', time.time() - t0))
    elif mode == 'sample':
        lo_, hi_, cnt, seed = int(sys.argv[3]), int(sys.argv[4]), int(sys.argv[5]), int(sys.argv[6])
        rnd = random.Random(seed); ns = sorted(set([lo_, hi_] + [int(lo_ * (hi_ / lo_) ** rnd.random()) for _ in range(cnt)]))
        TL = (F(sys.argv[7]), F(sys.argv[8])) if len(sys.argv) > 8 else None
        bad = []; alt = 0
        for n in ns:
            if check(c, n, *TL): continue
            import d3l_A                                   # float prefilter only: picks candidate grid points
            if any(check(c, n, *x) for x in d3l_A.fl_cands(c, n)): alt += 1
            else: bad.append(n)
        print(RN + ' checker B  c=%s: %d values of n in [%d, %d] (log-uniform, seed %d) at (T, lam)=(%s, %s) (other grid points for %d n): not certified %s; %.0f s'
              % (c, len(ns), lo_, hi_, seed, TL[0], TL[1], alt, bad or 'none', time.time() - t0))
