# band070 checker A for row D3L (note: notes/band070-claude-2026-12-04.md, section 4).
# Conditions (C1L) and (C2L) at M0 = c n^2, for n in a block [n1, n2] (all quantities as intervals over the block),
# outward-rounded double intervals (iv.py).  Case 1 in the expanded quadratic form (exact sup of a quadratic);
# Case 2 per y-piece, G >= 0 on the u-range by bisection with the mean-value form.
# usage:  d3l_A.py sweep c n_lo n_hi        -> last failing n in [n_lo, n_hi] and the grid point used per block
#         d3l_A.py fail c n                 -> certify that every grid point (T, lam) fails at n
#         d3l_A.py pass c n T lam           -> check one point
import sys, math, time
from fractions import Fraction as F
from iv import I, cv, sqrt, cbrt, imin, imax, pos, meet

P = 16                                      # number of y-pieces in Case 2
TG = [F(i, 100) for i in range(150, 451)]   # T grid
LAMS = [F(i, 8) for i in range(9)]          # lambda grid
# rows: D3L (V_min an antichain triple, k <= n+1) and D2nL (V = {v, w} antichain, k <= n+3); select with env ROW
import os
ROWS = {'D3L': dict(q=3, dl=F(4, 15), u=8, e=7, kex=1, cV=F(4, 3), kap=5, vvt=F(4, 5), ycap=F(5, 3), kc=(F(8, 3), 6), cmin=F(16, 25)),
        'D2nL': dict(q=2, dl=F(1, 3), u=4, e=3, kex=3, cV=F(1, 2), kap=2, vvt=F(2, 5), ycap=F(5, 4), kc=(F(2), 2), cmin=F(8, 15)),
        'D2cL': dict(q=1, dl=F(1, 2), u=2, e=1, kex=3, cV=F(0), kap=0, vvt=F(0), ycap=F(1), kc=(F(2), 0), cmin=F(1, 2), ym=F(2)),
        'D1L':  dict(q=1, dl=F(1, 2), u=2, e=1, kex=1, cV=F(0), kap=0, vvt=F(0), ycap=F(1), kc=None, cmin=F(1, 2), ym='sqrt')}
RN = os.environ.get('ROW', 'D3L'); R = ROWS[RN]
DEL, QQ, UU, EE = R['dl'], R['q'], R['u'], R['e']
def setrow(name):
    global RN, R, DEL, QQ, UU, EE
    RN = name; R = ROWS[name]; DEL, QQ, UU, EE = R['dl'], R['q'], R['u'], R['e']

def base(c, n1, n2):
    n = I(float(n1), float(n2)); M = I(cv(c * n1 * n1).lo, cv(c * n2 * n2).hi)
    kmax = n + R['kex']; sig = sqrt(M / kmax); X = 1 / cbrt(M)
    eta = imin(1 / sig, X / (1 - X)); A = 1 + eta
    tau = M / (2 * n); yo = M / (2 * n - 1); m0 = cbrt(M)
    ymo = R.get('ym', QQ); ym = sqrt(M) if ymo == 'sqrt' else cv(ymo) * yo; d = ym - QQ
    klo = ym if R['kc'] is None else imax(cv(R['kc'][0]) * yo - R['kc'][1], yo)
    return dict(n=n, M=M, kmax=kmax, A=A, tau=tau, ym=ym, d=d, m0=m0, klo=klo, sM=sqrt(M))

def qsup(a0, a1, a2, X):
    """upper bound of sup_{0<=x<=X} a0 + a1 x + a2 x^2 (intervals a_i, X >= 0 exact float)."""
    g0, g1, g2 = a0.hi, a1.hi, a2.hi
    ub = max(g0, (I(g0) + I(g1) * X + I(g2) * (I(X) * X)).hi)
    if g2 < 0:
        v = -g1 / (2 * g2)
        if 0 < v < X: ub = max(ub, (I(g0) - I(g1) * g1 / (4 * I(g2))).hi)
    return ub

def case1(p, T, cert=False):
    """(C1L).  Returns (ok, worst upper bound) or, with cert, whether a certified violation was found."""
    A, tau, ym, d, m0, M, n = p['A'], p['tau'], p['ym'], p['d'], p['m0'], p['M'], p['n']
    assert c_glob[0] >= R['cmin']
    if cert:
        if m0.lo > d.hi or A.lo > 2: return True, 'side'
    else:
        if not (m0.hi <= d.lo and A.hi <= 2): return False, 'side'
    X = 1.0 / float(T)
    if cert: X = float(I(1.0) .__truediv__(cv(T)).lo)     # a point inside (0, 1/T]
    worst = -1.0; viol = None
    for br in ('tau', 'm0'):
        t = tau if br == 'tau' else m0
        tM = 1 / (2 * n) if br == 'tau' else m0 / M
        A2 = A.sq(); t2 = t.sq()
        P0 = A2 / t2 + A2 * tM
        P1 = 1 - 2 * d * A2 / t2 + (2 * QQ - 1) * A / t + A * tM * (2 * ym - t - 2 * d * A)
        P2 = A2 * d.sq() / t2 - (2 * QQ - 1) * A * d / t + QQ * (QQ - 1) + A * d * tM * (A * d - 2 * ym + t)
        if br == 'tau': P2 = P2 + cv(R['vvt']) * ym
        for k in (p['klo'], p['kmax']):
            a0 = k * P0; a1 = P1; a2 = P2 / k
            if br == 'm0': a2 = a2 + cv(R['cV']) + cv(R['cV'] * R['kap']) / k
            if not cert:
                worst = max(worst, qsup(a0, a1, a2, X))
            else:
                xs = [0.0, X]; g0, g1, g2 = a0.mid(), a1.mid(), a2.mid()
                if g2 < 0 and 0 < -g1 / (2 * g2) < X: xs.append(-g1 / (2 * g2))
                for x in xs:
                    v = a0 + a1 * x + a2 * (I(x) * x)
                    if v.lo >= 1: viol = (br, x, v)
    if cert: return viol is not None, viol
    return worst < 1, worst

def Psi(Z, tau):  # max_{0<y<=tau} y(Z-y) = Z^2/4 - (max(0, Z/2 - tau))^2
    return Z.sq() / 4 - pos(Z / 2 - tau).sq()

def Gfun(u, Y, Z, sM, dl, U, b):
    return dl * (sM * u - Z * u * u.sq() / (2 * sM) + u.sq().sq() * u / (2 * sM)) - U / 2 * Y - b * u.sq()
def Gder(u, Z, sM, dl, b):
    u2 = u.sq()
    return dl * (sM - 3 * Z * u2 / (2 * sM) + 5 * u2.sq() / (2 * sM)) - 2 * b * u

def Gnonneg(ulo, uhi, Y, Z, sM, dl, U, b, maxn=4000):
    """True if G >= 0 on [ulo, uhi] (certified); else (False, point, value) with a certified negative point if found."""
    stack = [(ulo, uhi)]; cnt = 0
    while stack:
        a, c_ = stack.pop(); cnt += 1
        if cnt > maxn: return False, None
        u = I(a, c_); m = 0.5 * (a + c_)
        nv = Gfun(u, Y, Z, sM, dl, U, b)
        mv = Gfun(I(m), Y, Z, sM, dl, U, b) + Gder(u, Z, sM, dl, b) * (u - m)
        lo = max(nv.lo, mv.lo)
        if lo >= 0: continue
        pv = Gfun(I(m), Y, Z, sM, dl, U, b)
        if pv.hi < 0: return False, (m, pv)
        if c_ - a < 1e-9 * max(1.0, abs(c_)): return False, None
        stack.append((a, m)); stack.append((m, c_))
    return True, cnt

def case2(p, T, lam, cert=False):
    """(C2L) with P pieces.  Without cert: (True, info) if certified to hold.  With cert: (True, reason) if a
    certified violation was found."""
    n, M, tau, ym, m0, A, kmax, sM = p['n'], p['M'], p['tau'], p['ym'], p['m0'], p['A'], p['kmax'], p['sM']
    lamI = cv(lam); dl = lamI + (1 - lamI) * cv(DEL); rho = lamI / dl
    E = lamI * (1 + QQ) + (1 - lamI) * (EE + 1); U = lamI + (1 - lamI) * UU; b = E - U / 2
    TI = cv(T)
    ymax = imin(cv(R['ycap']) * (kmax + R['kap']), TI * kmax + QQ)
    Yb = lambda y: A * (TI * kmax + QQ - y)
    Zb = lambda y: Yb(y) + 2 * rho * y
    ulo = sqrt(m0).lo; nG = 0
    for j in range(P):
        ya = ym + (ymax - ym) * j / P; yb = ym + (ymax - ym) * (j + 1) / P
        Ya = Yb(ya)
        if (Ya.hi if not cert else Ya.lo) <= m0.lo: continue           # r = 0 only
        th = Psi(imax(Zb(ya), Zb(yb)), tau) / (2 * M)
        if not cert and th.hi >= 1: return False, ('theta', j)
        if cert and th.lo >= 1: return True, ('theta', j, th)
        yh = imin(tau, Ya)
        v1 = dl * sqrt(M / yh) * (1 - rho * yh * yb / M)
        if not cert and v1.lo < E.hi: return False, ('r1', j, v1)
        if cert and v1.hi < E.lo: return True, ('r1', j, v1)
        uh2 = imin(tau, Ya / 2)
        if uh2.hi >= m0.lo and not (cert and uh2.lo < m0.hi):
            uhi = sqrt(uh2).hi if not cert else sqrt(uh2).lo
            for y in (ya, yb):
                Y, Z = Yb(y), Zb(y)
                if not cert:
                    ok, info = Gnonneg(ulo, uhi, Y, Z, sM, dl, U, b)
                    if not ok: return False, ('G', j, info)
                    nG += info
                else:
                    for i in range(201):
                        u = ulo + (uhi - ulo) * i / 200
                        if not (sqrt(m0).hi <= u <= uhi): continue
                        g = Gfun(I(u), Y, Z, sM, dl, U, b)
                        if g.hi < 0: return True, ('G', j, u, g)
        # (v): M-monotonicity of the r >= 2 step
        need_v = (Ya / 2).hi >= tau.lo if not cert else (Ya / 2).lo >= tau.hi
        if need_v:
            for y in (ya, yb):
                Z = Zb(y); kap = dl * (1 - Psi(Z, tau) / (2 * M))
                gt = kap * sM * sqrt(tau) - U / 2 * Yb(y) - b * tau
                if not cert and gt.lo < 0: return False, ('v', j, gt)
                if cert and gt.hi < 0: return True, ('v', j, gt)
    if cert: return False, None
    return True, nG

c_glob = [F(1)]
def check(c, n1, n2, T, lam):
    c_glob[0] = c; p = base(c, n1, n2)
    ok, w = case1(p, T)
    if not ok: return False, ('C1', w)
    ok, w = case2(p, T, lam)
    if not ok: return False, ('C2', w)
    return True, w

# ---------------------------------------------------------------- float prefilter (not a certificate)
def fl_cands(c, n, maxc=8):
    cf = float(c); M = cf * n * n; kmax = n + R['kex']; q_ = QQ; sig = math.sqrt(M / kmax); X = M ** (-1 / 3)
    A = 1 + min(1 / sig, X / (1 - X)); tau = M / (2 * n); yo = M / (2 * n - 1); ymo = R.get('ym', q_); ym = math.sqrt(M) if ymo == 'sqrt' else float(ymo) * yo; d = ym - q_
    m0 = M ** (1 / 3); klo = ym if R['kc'] is None else max(float(R['kc'][0]) * yo - R['kc'][1], yo); sM = math.sqrt(M)
    if m0 > d or A > 2: return []
    def qmax(a0, a1, a2, X):
        v = [a0, a0 + a1 * X + a2 * X * X]
        if a2 < 0 and 0 < -a1 / (2 * a2) < X: v.append(a0 - a1 * a1 / (4 * a2))
        return max(v)
    def c1(T):
        X = 1 / T; w = 0
        for t, tM, extra in ((tau, 1 / (2 * n), float(R['vvt']) * ym), (m0, m0 / M, 0)):
            P0 = A * A / t ** 2 + A * A * tM; P1 = 1 - 2 * d * A * A / t ** 2 + (2 * q_ - 1) * A / t + A * tM * (2 * ym - t - 2 * d * A)
            P2 = A * A * d * d / t ** 2 - (2 * q_ - 1) * A * d / t + q_ * (q_ - 1) + A * d * tM * (A * d - 2 * ym + t) + extra
            for k in (klo, kmax):
                a2 = P2 / k + ((float(R['cV']) * (1 + R['kap'] / k)) if t == m0 else 0)
                w = max(w, qmax(k * P0, P1, a2, X))
        return w < 1 - 1e-9
    def Ps(Z): return Z * Z / 4 - max(0, Z / 2 - tau) ** 2
    def c2(T, lam):
        dl = lam + (1 - lam) * float(DEL); rho = lam / dl; E = (1 + q_) * lam + (EE + 1) * (1 - lam); U = lam + UU * (1 - lam); b = E - U / 2
        ymax = min(float(R['ycap']) * (kmax + R['kap']), T * kmax + q_)
        Yb = lambda y: A * (T * kmax + q_ - y); Zb = lambda y: Yb(y) + 2 * rho * y
        G = lambda u, Y, Z: dl * (sM * u - Z * u ** 3 / (2 * sM) + u ** 5 / (2 * sM)) - U / 2 * Y - b * u * u
        for j in range(P):
            ya = ym + (ymax - ym) * j / P; yb = ym + (ymax - ym) * (j + 1) / P; Ya = Yb(ya)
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
    for T in TG:
        if not c1(float(T)): continue
        for lam in LAMS:
            if c2(float(T), float(lam)): out.append((T, lam))
        if len(out) >= maxc: break
    return out

def sweep(c, lo, hi, out=sys.stdout):
    t0 = time.time(); last_fail = None; n = lo; cur = None; nblk = 0; used = {}
    def try_block(n1, n2):
        nonlocal cur
        cands = ([cur] if cur else [])
        for attempt in range(2):
            for TL in cands:
                ok, _ = check(c, n1, n2, *TL)
                if ok: cur = TL; return True
            if attempt == 0:
                cands = [x for x in fl_cands(c, (n1 + n2) // 2) if x != cur]
        return False
    while n <= hi:
        w = 1 if n < 3000 else max(1, n // 2000)
        n2 = min(hi, n + w - 1)
        stack = [(n, n2)]
        while stack:
            a, b_ = stack.pop(); nblk += 1
            if try_block(a, b_):
                used[cur] = used.get(cur, 0) + (b_ - a + 1); continue
            if a == b_: last_fail = a if last_fail is None or a > last_fail else last_fail; continue
            m = (a + b_) // 2; stack.append((m + 1, b_)); stack.append((a, m))
        n = n2 + 1
        if nblk % 500 == 0: print('  ... n=%d blocks=%d last_fail=%s %.0fs' % (n, nblk, last_fail, time.time() - t0), file=out, flush=True)
    return last_fail, nblk, used, time.time() - t0

def certify_fail(c, n):
    c_glob[0] = c; p = base(c, n, n); bad = []
    for T in TG:
        f1, w1 = case1(p, T, cert=True)
        for lam in LAMS:
            if f1: continue
            f2, w2 = case2(p, T, lam, cert=True)
            if not f2: bad.append((T, lam))
    return bad

if __name__ == '__main__':
    mode = sys.argv[1]; c = F(sys.argv[2])
    if mode == 'sweep':
        lo, hi = int(sys.argv[3]), int(sys.argv[4])
        lf, nb, used, dt = sweep(c, lo, hi)
        print(RN + ' checker A  c=%s  n in [%d, %d]: last failing n = %s (so the row holds on [%s, %d]); blocks %d; %.0f s'
              % (c, lo, hi, lf, (lf + 1) if lf else lo, hi, nb, dt))
        print('  grid points used (T, lam): n-count  ' + ', '.join('(%s, %s): %d' % (a, b, k) for (a, b), k in sorted(used.items())))
    elif mode == 'fail':
        n = int(sys.argv[3]); t0 = time.time(); bad = certify_fail(c, n)
        print(RN + ' checker A  c=%s  n=%d: %d grid points (T in 1.50..4.50 step 0.01, lam in i/8), not certified failing: %s; %.0f s'
              % (c, n, len(TG) * len(LAMS), bad if bad else 'none -> certified FAIL at every grid point', time.time() - t0))
    elif mode == 'pass':
        n = int(sys.argv[3]); T = F(sys.argv[4]); lam = F(sys.argv[5])
        print(check(c, n, n, T, lam))
