# lower060: row D3Y = S30's D3L / S33's D3Lv (q = 3, V_min an antichain triple, k <= n+1) with
#   Case 1 (C1Y-s): the tau-branch keeps y = y_V free (sup over y in [y_m, cap(k)], no y_V -> y_m shortcut) and bounds the
#                   V-V sum by Lemma VVs:  sum_ordered M/lcm <= Rh(y/y_o) y,  Rh(s) = 11/25 (s < 29/8), 16/29 (s < 19/4),
#                   12/19 (s < 31/6), 20/31;  the m0-branch is C1Q's with c_V (k + kappa) from the new cap;
#   cap (Lemma VV3, triple term): y_V < (31/22)(k + 6)  (was (31/21)(k + 5)), so c_V = (20/31)(31/22) = 10/11, kappa = 6;
#   Case 2: S30's (C2J) unchanged except the cap (y_max = min((31/22)(k_max + 6), T k_max + 3)).
# Note: notes/lower060-claude-2026-12-04.md.  Imports band070's d3l_A.py (checker A: base(), case2, iv.py) and d3l_B.py
# (checker B: Row, case2 and the m0-branch Phi) read-only; the new tau-branch is coded twice, independently:
#   A: expanded coefficients a0 + a1 x + a2 x^2 (exact sup in x of a quadratic with interval coefficients), bisection in y
#      (families F1 k = k_max, F2 k = k_lo, F3 y = cap(k)), IEEE double intervals (iv.py);
#   B: unexpanded k Phi_tau(x/k; y), 2-D box bisection in (x, y) resp. (x, k), mpmath intervals (30 digits).
# usage: d3y.py sweep c lo hi | fail c n | pass c n T lam | Bpass c n T lam | Bfail c n | Bsample c lo hi count seed T lam
import sys, os, math, time, random
sys.dont_write_bytecode = True
sys.path.insert(0, '/path/to/erdos-708/src/hall_dec3/band070')
from fractions import Fraction as F
import d3l_A as A
from iv import I, cv, sqrt as isqrt, imin, imax
YCAP, KAP, CV = F(31, 22), 6, F(10, 11)
assert CV == F(20, 31) * YCAP
A.ROWS['D3Y'] = dict(q=3, dl=F(4, 15), u=8, e=7, kex=1, cV=CV, kap=KAP, vvt=F(20, 31), ycap=YCAP, kc=(F(8, 3), 6), cmin=F(0))
A.setrow('D3Y')
import d3l_B as B
B.ROWS['D3Y'] = (3, F(4, 15), 8, 7, 1, CV, KAP, F(20, 31), YCAP, (F(8, 3), 6), 3)
B.RN = 'D3Y'; B.Q, B.DM, B.UQ, B.EQ, B.KEX, B.CV, B.KAP, B.VVT, B.YCAP, B.KC, B.YMQ = B.ROWS['D3Y']

# ------------------------------------------------------------------ checker A (double intervals)
STEPS_A = [(F(29, 8), F(11, 25)), (F(19, 4), F(16, 29)), (F(31, 6), F(12, 19))]
def RhA_hi(s_hi):                   # upper bound of Rh on {s <= s_hi} (Rh nondecreasing, steps at s < limit)
    for lim, r in STEPS_A:
        if s_hi < float(lim) and F(s_hi) < lim: return cv(r).hi
    return cv(F(20, 31)).hi
def qsup(a0, a1, a2, X): return A.qsup(a0, a1, a2, X)
def coefA(p, k, y):
    """interval coefficients of f(x) = k Phi_tau(x/k; y) for y in the interval y, k an interval."""
    Ab, tau, M, yo = p['A'], p['tau'], p['M'], p['yo']
    d = y - 3; P0 = Ab.sq() / tau.sq() + Ab.sq() * tau / M
    assert y.lo >= 0
    h = I(0.0, RhA_hi((y / yo).hi)) * y          # 0 <= Rh(y/yo) y <= Rh(sup s) sup y
    a0 = k * P0
    a1 = 1 - 2 * d * P0 + 5 * Ab / tau + Ab * tau * (2 * y - tau) / M
    a2 = (d.sq() * P0 - 5 * Ab * d / tau + 6 - Ab * tau * d * (2 * y - tau) / M + h) / k
    return a0, a1, a2
def tau_branch_A(p, T, maxbox=20000):
    X = 1.0 / float(T); X = (I(1.0) / cv(T)).hi
    ym, kl, km = p['ym'], p['klo'], p['kmax']; cap = lambda k: cv(YCAP) * (k + KAP)
    cnt = 0
    # F1, F2: fixed k, y in [ym, cap(k)]
    for k in (km, kl):
        ylo, yhi = ym.lo, cap(k).hi
        stack = [(ylo, yhi)]
        while stack:
            a, b = stack.pop(); cnt += 1
            if cnt > maxbox: return False, ('boxes', float(T))
            a0, a1, a2 = coefA(p, k, I(a, b))
            if qsup(a0, a1, a2, X) < 1: continue
            if b - a < 1e-7 * b: return False, ('F1/2', a, b)
            m = 0.5 * (a + b); stack += [(a, m), (m, b)]
    # F3: y = cap(k), k in [klo, kmax]
    stack = [(kl.lo, km.hi)]
    while stack:
        a, b = stack.pop(); cnt += 1
        if cnt > maxbox: return False, ('boxes3', float(T))
        k = I(a, b); a0, a1, a2 = coefA(p, k, cap(k))
        if qsup(a0, a1, a2, X) < 1: continue
        if b - a < 1e-7 * b: return False, ('F3', a, b)
        m = 0.5 * (a + b); stack += [(a, m), (m, b)]
    return True, cnt
def m0_branch_A(p, T):
    Ab, M, m0, ym, d = p['A'], p['M'], p['m0'], p['ym'], p['d']
    X = (I(1.0) / cv(T)).hi
    P0 = Ab.sq() / m0.sq() + Ab.sq() * m0 / M
    P1 = 1 - 2 * d * Ab.sq() / m0.sq() + 5 * Ab / m0 + Ab * (m0 / M) * (2 * ym - m0 - 2 * d * Ab)
    P2 = Ab.sq() * d.sq() / m0.sq() - 5 * Ab * d / m0 + 6 + Ab * d * (m0 / M) * (Ab * d - 2 * ym + m0)
    w = -1.0
    for k in (p['klo'], p['kmax']):
        w = max(w, qsup(k * P0, P1, P2 / k + cv(CV) + cv(CV * KAP) / k, X))
    return w < 1, w
def case1A(p, T):
    if not (p['m0'].hi <= p['d'].lo and p['A'].hi <= 2): return False, 'side'
    ok, w = m0_branch_A(p, T)
    if not ok: return False, ('m0', w)
    return tau_branch_A(p, T)
def checkA(c, n1, n2, T, lam):
    A.c_glob[0] = c; p = A.base(c, n1, n2)
    p['yo'] = p['M'] / (2 * p['n'] - 1)
    ok, w = case1A(p, T)
    if not ok: return False, ('C1', w)
    ok, w = A.case2(p, T, lam)
    if not ok: return False, ('C2', w)
    return True, w
# certified failure (A): a point where the tau-branch bound is >= 1, or m0-branch, or A.case2(cert)
def case1A_fail(p, T):
    if p['m0'].lo > p['d'].hi or p['A'].lo > 2: return True
    X = (I(1.0) / cv(T)).lo
    Ab, M, m0, ym, d = p['A'], p['M'], p['m0'], p['ym'], p['d']
    P0 = Ab.sq() / m0.sq() + Ab.sq() * m0 / M
    P1 = 1 - 2 * d * Ab.sq() / m0.sq() + 5 * Ab / m0 + Ab * (m0 / M) * (2 * ym - m0 - 2 * d * Ab)
    P2 = Ab.sq() * d.sq() / m0.sq() - 5 * Ab * d / m0 + 6 + Ab * d * (m0 / M) * (Ab * d - 2 * ym + m0)
    for k in (p['klo'], p['kmax']):
        for i in range(1, 33):
            x = X * i / 32; v = k * P0 + P1 * x + (P2 / k + cv(CV) + cv(CV * KAP) / k) * (I(x) * x)
            if v.lo >= 1: return True
    # tau-branch: the bound at a point is only an upper bound; a "failure" means the sufficient condition fails there.
    # Rh lower value at a point y: Rh(y/yo) evaluated with s.lo (Rh nondecreasing).
    def Rlo(s_lo):
        for lim, r in STEPS_A:
            if s_lo < float(lim): return cv(r).lo
        return cv(F(20, 31)).lo
    for k in (p['kmax'], p['klo']):
        capk = cv(YCAP) * (k + KAP)
        ys = [ym.hi + (capk.lo - ym.hi) * j / 160 for j in range(161)]
        ys += [(cv(lim) * p['yo']).hi * (1 + 1e-12) for lim, _ in STEPS_A]      # just above each step of Rh
        for y in ys:
            if y > capk.lo or y < ym.hi: continue
            yI = I(y); s = yI / p['yo']
            d_ = yI - 3; P0 = Ab.sq() / p['tau'].sq() + Ab.sq() * p['tau'] / M
            a1 = 1 - 2 * d_ * P0 + 5 * Ab / p['tau'] + Ab * p['tau'] * (2 * yI - p['tau']) / M
            a2 = (d_.sq() * P0 - 5 * Ab * d_ / p['tau'] + 6 - Ab * p['tau'] * d_ * (2 * yI - p['tau']) / M + I(Rlo(s.lo)) * yI) / k
            for i in range(1, 33):
                x = X * i / 32; v = k * P0 + a1 * x + a2 * (I(x) * x)
                if v.lo >= 1: return True
    return False
def certify_fail_A(c, n):
    A.c_glob[0] = c; p = A.base(c, n, n); p['yo'] = p['M'] / (2 * p['n'] - 1); bad = []
    for T in A.TG:
        if case1A_fail(p, T): continue
        for lam in A.LAMS:
            f2, _ = A.case2(p, T, lam, cert=True)
            if not f2: bad.append((T, lam))
    return bad

# ------------------------------------------------------------------ float prefilter (proposes grid points only)
def fl_cands(c, n, maxc=6):
    cf = float(c); M = cf * n * n; kmax = n + 1; sig = math.sqrt(M / kmax); X = M ** (-1 / 3)
    Ab = 1 + min(1 / sig, X / (1 - X)); tau = M / (2 * n); yo = M / (2 * n - 1); ym = 3 * yo; m0 = M ** (1 / 3)
    klo = max(8 / 3 * yo - 6, yo); sM = math.sqrt(M); cap = lambda k: 31 / 22 * (k + 6)
    if m0 > ym - 3 or Ab > 2: return []
    def Rh(s):
        for lim, r in STEPS_A:
            if s < float(lim): return float(r)
        return 20 / 31
    def f(x, k, y):
        xi = x / k; w = 1 - (y - 3) * xi
        return k * (xi + Ab * Ab * w * w / tau ** 2 + 5 * Ab * w * xi / tau + 6 * xi * xi + Ab * w * tau * (Ab * w + (2 * y - tau) * xi) / M + Rh(y / yo) * y * xi * xi)
    def c1(T):
        Xx = 1 / T; d = ym - 3
        P0 = Ab * Ab / m0 ** 2 + Ab * Ab * m0 / M; P1 = 1 - 2 * d * Ab * Ab / m0 ** 2 + 5 * Ab / m0 + Ab * m0 / M * (2 * ym - m0 - 2 * d * Ab)
        P2 = Ab * Ab * d * d / m0 ** 2 - 5 * Ab * d / m0 + 6 + Ab * d * m0 / M * (Ab * d - 2 * ym + m0)
        for k in (klo, kmax):
            for i in range(11):
                x = Xx * i / 10
                if k * P0 + P1 * x + (P2 / k + 10 / 11 * (1 + 6 / k)) * x * x >= 1 - 1e-9: return False
        for k in (klo, kmax):
            for j in range(61):
                y = ym + (cap(k) - ym) * j / 60
                if f(Xx, k, y) >= 1 - 1e-9: return False
        for j in range(31):
            k = klo + (kmax - klo) * j / 30
            if f(Xx, k, cap(k)) >= 1 - 1e-9: return False
        return True
    def Ps(Z): return Z * Z / 4 - max(0, Z / 2 - tau) ** 2
    def c2(T, lam):
        dl = lam + (1 - lam) * 4 / 15; rho = lam / dl; E = 4 * lam + 8 * (1 - lam); U = lam + 8 * (1 - lam); b = E - U / 2
        ymax = min(cap(kmax), T * kmax + 3)
        Yb = lambda y: Ab * (T * kmax + 3 - y); Zb = lambda y: Yb(y) + 2 * rho * y
        G = lambda u, Y, Z: dl * (sM * u - Z * u ** 3 / (2 * sM) + u ** 5 / (2 * sM)) - U / 2 * Y - b * u * u
        for j in range(16):
            ya = ym + (ymax - ym) * j / 16; yb = ym + (ymax - ym) * (j + 1) / 16; Ya = Yb(ya)
            if Ya <= m0: continue
            if Ps(max(Zb(ya), Zb(yb))) / (2 * M) >= 1 - 1e-9: return False
            yh = min(tau, Ya)
            if dl * math.sqrt(M / yh) * (1 - rho * yh * yb / M) < E * (1 + 1e-9): return False
            uh2 = min(tau, Ya / 2)
            if uh2 >= m0:
                ul, uh = math.sqrt(m0), math.sqrt(uh2)
                for i in range(41):
                    u = ul + (uh - ul) * i / 40
                    if G(u, Yb(ya), Zb(ya)) < 1e-9 * sM * u or G(u, Yb(yb), Zb(yb)) < 1e-9 * sM * u: return False
            if Ya / 2 >= tau:
                for y in (ya, yb):
                    if dl * (1 - Ps(Zb(y)) / (2 * M)) * sM * math.sqrt(tau) - U / 2 * Yb(y) - b * tau < 0: return False
        return True
    out = []
    for T in A.TG:
        if not c1(float(T)): continue
        for lam in sorted(A.LAMS, reverse=True):
            if c2(float(T), float(lam)): out.append((T, lam))
        if len(out) >= maxc: break
    return out

def sweep(c, lo, hi):
    t0 = time.time(); last_fail = None; cur = None; used = {}
    for n in range(lo, hi + 1):
        ok = False
        cands = ([cur] if cur else []) + [x for x in fl_cands(c, n) if x != cur]
        for TL in cands:
            if checkA(c, n, n, *TL)[0]: cur = TL; ok = True; break
        if ok: used[cur] = used.get(cur, 0) + 1
        else: last_fail = n
    return last_fail, used, time.time() - t0

# ------------------------------------------------------------------ checker B (mpmath intervals, unexpanded)
iv = B.iv; q, lo, hi = B.q, B.lo, B.hi
STEPS_B = ((29, 8, 11, 25), (19, 4, 16, 29), (31, 6, 12, 19))
def RhB(s, upper=True):
    v = hi(s) if upper else lo(s)
    for a, b, r1, r2 in STEPS_B:
        if v * b < a: return iv.mpf(r1) / r2          # s < a/b
    return iv.mpf(20) / 31
def PhiTauB(s, xi, y, upper=True):
    Ab, M, tau = s.A, s.M, s.tau
    w = 1 - (y - 3) * xi
    h = RhB(y / s.yo, upper) * y
    return xi + Ab * Ab * w * w / (tau * tau) + 5 * Ab * w * xi / tau + 6 * xi * xi + Ab * w * tau * (Ab * w + (2 * y - tau) * xi) / M + h * xi * xi
def capB(k): return q(YCAP) * (k + KAP)
def tauB_ok(s, T, maxbox=400000):
    X = hi(1 / q(T)); cnt = 0
    def box2(k_fixed, ylo, yhi):
        nonlocal cnt
        stack = [(iv.mpf(0), iv.mpf(X), ylo, yhi)]
        while stack:
            xa, xb, ya, yb = stack.pop(); cnt += 1
            if cnt > maxbox: return False
            xI = iv.mpf([lo(xa), hi(xb)]); yI = iv.mpf([lo(ya), hi(yb)])
            if hi(k_fixed * PhiTauB(s, xI / k_fixed, yI)) < 1: continue
            xm = iv.mpf(lo((xa + xb) / 2)); ymid = iv.mpf(lo((ya + yb) / 2))
            if lo(k_fixed * PhiTauB(s, xm / k_fixed, ymid, upper=False)) >= 1: return False
            if hi(xb) - lo(xa) > (hi(yb) - lo(ya)) / hi(s.ym) * X: stack += [(xa, xm, ya, yb), (xm, xb, ya, yb)]
            else: stack += [(xa, xb, ya, ymid), (xa, xb, ymid, yb)]
        return True
    for k in (s.kmax, s.klo):
        if not box2(k, iv.mpf(lo(s.ym)), iv.mpf(hi(capB(k)))): return False
    stack = [(iv.mpf(0), iv.mpf(X), iv.mpf(lo(s.klo)), iv.mpf(hi(s.kmax)))]
    while stack:
        xa, xb, ka, kb = stack.pop(); cnt += 1
        if cnt > maxbox: return False
        xI = iv.mpf([lo(xa), hi(xb)]); kI = iv.mpf([lo(ka), hi(kb)])
        if hi(kI * PhiTauB(s, xI / kI, capB(kI))) < 1: continue
        xm = iv.mpf(lo((xa + xb) / 2)); km = iv.mpf(lo((ka + kb) / 2))
        if lo(km * PhiTauB(s, xm / km, capB(km), upper=False)) >= 1: return False
        if hi(xb) - lo(xa) > (hi(kb) - lo(ka)) / hi(s.kmax) * X: stack += [(xa, xm, ka, kb), (xm, xb, ka, kb)]
        else: stack += [(xa, xb, ka, km), (xa, xb, km, kb)]
    return True
def m0B_ok(s, T):
    """m0-branch, unexpanded k Phi_m0(x/k) (d3l_B.Row.Phi with c_V = 10/11, kappa = 6), bisection in x."""
    X = 1 / q(T)
    for k in (s.klo, s.kmax):
        stack = [(iv.mpf(0), iv.mpf(hi(X)))]; cnt = 0
        while stack:
            a, b = stack.pop(); cnt += 1
            if cnt > 20000: return False
            x = iv.mpf([lo(a), hi(b)])
            if hi(k * s.Phi(s.m0, x / k, k)) < 1: continue
            m = iv.mpf(lo((a + b) / 2))
            if lo(k * s.Phi(s.m0, m / k, k)) >= 1: return False
            stack += [(a, m), (m, b)]
    return True
def case2B_fail_end(s, T, lam):
    """certified violation of a C2J condition at the right end u = sqrt(min(tau, Y_a/2)) of the G-interval, and on a
    fine grid next to it (B.Row.case2(cert=True) samples only interior points i/200).  Same formulas as B.Row.case2."""
    q, mn, mx, lo, hi, iv = B.q, B.mn, B.mx, B.lo, B.hi, B.iv
    M, tau, m0, Ab, kmax = s.M, s.tau, s.m0, s.A, s.kmax
    lam = q(lam); dl = lam + (1 - lam) * q(B.DM); rho = lam / dl
    E = (B.Q + 1) * lam + (B.EQ + 1) * (1 - lam); U = lam + B.UQ * (1 - lam); b = E - U / 2
    T = q(T); ymax = mn(q(B.YCAP) * (kmax + B.KAP), T * kmax + B.Q); ym = s.ym; sM = iv.sqrt(M)
    Yb = lambda y: Ab * (T * kmax + B.Q - y)
    Zb = lambda y: Yb(y) + 2 * rho * y
    G = lambda u, Y, Z: dl * (sM * u - Z * u ** 3 / (2 * sM) + u ** 5 / (2 * sM)) - U / 2 * Y - b * u * u
    for j in range(B.PIECES):
        ya = ym + (ymax - ym) * j / B.PIECES; yb = ym + (ymax - ym) * (j + 1) / B.PIECES; Ya = Yb(ya)
        if hi(Ya) <= hi(m0): continue
        uh2 = mn(tau, Ya / 2)
        if not lo(uh2) > hi(m0): continue
        ua = iv.mpf(hi(iv.sqrt(m0))); ub = iv.mpf(lo(iv.sqrt(uh2)))
        for y in (ya, yb):
            Y, Z = Yb(y), Zb(y)
            for i in range(0, 201):
                u = iv.mpf(lo(ub - (ub - ua) * i / 20000))
                if lo(u) < hi(ua): break
                if hi(G(u, Y, Z)) < 0: return True
    return False
def rowB(c, n):
    s = B.Row(c, n); s.yo = s.M / (2 * n - 1); return s
def checkB(c, n, T, lam):
    s = rowB(c, n)
    if not (hi(s.m0) <= lo(s.d) and hi(s.A) <= 2): return False
    return m0B_ok(s, T) and tauB_ok(s, T) and s.case2(T, lam)

if __name__ == '__main__':
    mode = sys.argv[1]; c = F(sys.argv[2]); t0 = time.time()
    if mode == 'sweep':
        lo_, hi_ = int(sys.argv[3]), int(sys.argv[4])
        lf, used, dt = sweep(c, lo_, hi_)
        print('D3Y checker A  c=%s  n in [%d, %d]: last failing n = %s (row holds on [%s, %d]); %.0f s'
              % (c, lo_, hi_, lf, (lf + 1) if lf else lo_, hi_, dt), flush=True)
        print('  grid points used (T, lam): n-count  ' + ', '.join('(%s, %s): %d' % (a, b, k) for (a, b), k in sorted(used.items())))
    elif mode == 'fail':
        n = int(sys.argv[3]); bad = certify_fail_A(c, n)
        print('D3Y checker A  c=%s  n=%d: %d grid points, not certified failing: %s; %.0f s'
              % (c, n, len(A.TG) * len(A.LAMS), bad if bad else 'none -> certified FAIL at every grid point', time.time() - t0))
    elif mode == 'pass':
        n, T, lam = int(sys.argv[3]), F(sys.argv[4]), F(sys.argv[5])
        print(checkA(c, n, n, T, lam))
    elif mode == 'cands':
        print(fl_cands(c, int(sys.argv[3]), 20))
    elif mode == 'Bpass':
        n, T, lam = int(sys.argv[3]), F(sys.argv[4]), F(sys.argv[5])
        print('D3Y checker B  c=%s n=%d (T, lam)=(%s, %s): %s; %.1f s' % (c, n, T, lam,
              'certified PASS' if checkB(c, n, T, lam) else 'not certified', time.time() - t0))
    elif mode == 'Bfail':
        n = int(sys.argv[3]); s = rowB(c, n); bad = []
        for T in B.TG:
            # certified failure of the sufficient condition: m0-branch or tau-branch value >= 1 at a point, or case2 cert
            X = 1 / q(T); fail1 = not (hi(s.m0) <= lo(s.d) and hi(s.A) <= 2)
            if not fail1:
                for k in (s.klo, s.kmax):
                    for i in range(1, 33):
                        x = iv.mpf(lo(X)) * i / 32
                        if lo(k * s.Phi(s.m0, x / k, k)) >= 1: fail1 = True
                for k in (s.kmax, s.klo):
                    if fail1: break
                    ytop = lo(capB(k))
                    ys = [iv.mpf(lo(iv.mpf(hi(s.ym)) + (iv.mpf(ytop) - iv.mpf(hi(s.ym))) * j / 80)) for j in range(81)]
                    ys += [iv.mpf(hi(iv.mpf(a) / b * s.yo) * (1 + 1e-20)) for a, b, _, _ in STEPS_B]   # just above each step
                    for y in ys:
                        if hi(y) > ytop or lo(y) < hi(s.ym): continue
                        for i in range(1, 17):
                            x = iv.mpf(lo(X)) * i / 16
                            if lo(k * PhiTauB(s, x / k, y, upper=False)) >= 1: fail1 = True; break
                        if fail1: break
            if fail1: continue
            for lam in B.LAMS:
                if not (s.case2(T, lam, cert=True) or case2B_fail_end(s, T, lam)): bad.append((str(T), str(lam)))
        print('D3Y checker B  c=%s n=%d: grid points not certified failing: %s; %.0f s'
              % (c, n, bad or 'none -> certified FAIL at every grid point', time.time() - t0))
    elif mode == 'Bsample':
        lo_, hi_, cnt, seed = int(sys.argv[3]), int(sys.argv[4]), int(sys.argv[5]), int(sys.argv[6])
        TL = (F(sys.argv[7]), F(sys.argv[8]))
        rnd = random.Random(seed); ns = sorted(set([lo_, hi_] + [rnd.randint(lo_, hi_) for _ in range(cnt)]))
        bad = []; alt = 0
        for n in ns:
            if checkB(c, n, *TL): continue
            if any(checkB(c, n, *x) for x in fl_cands(c, n)): alt += 1
            else: bad.append(n)
        print('D3Y checker B  c=%s: %d values of n in [%d, %d] (uniform, seed %d) at (T, lam)=(%s, %s) (other grid points for %d n): not certified %s; %.0f s'
              % (c, len(ns), lo_, hi_, seed, TL[0], TL[1], alt, bad or 'none', time.time() - t0))
