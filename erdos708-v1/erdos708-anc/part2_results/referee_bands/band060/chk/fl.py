# Float twin of rows.py, for searching grid points only (no rigor). Sampling-based sups.
import math
RHATF = [(29 / 8, 11 / 25), (19 / 4, 16 / 29), (31 / 6, 12 / 19), (1e300, 20 / 31)]
RSF = {
    'D3Y':  dict(q=3, dk=1, ymf=3, klo=lambda yo: 8 / 3 * yo - 6, cq=None, cV=10 / 11, kap=6,
                 cap=lambda k: 31 / 22 * (k + 6), cinv=lambda y: 22 / 31 * y - 6, due=(4 / 15, 8, 7)),
    'D3Lv': dict(q=3, dk=1, ymf=3, klo=lambda yo: 8 / 3 * yo - 6, cq=20 / 31, cV=20 / 21, kap=5,
                 cap=lambda k: 31 / 21 * (k + 5), due=(4 / 15, 8, 7)),
    'D2nL': dict(q=2, dk=3, ymf=2, klo=lambda yo: 2 * yo - 2, cq=2 / 5, cV=1 / 2, kap=2,
                 cap=lambda k: 5 / 4 * (k + 2), due=(1 / 3, 4, 3)),
    'D2cL': dict(q=1, dk=3, ymf=2, klo=lambda yo: 2 * yo, cq=0., cV=0., kap=0, cap=lambda k: k, due=(1 / 2, 2, 1)),
    'D1L':  dict(q=1, dk=1, ymf=None, klo=None, cq=0., cV=0., kap=0, cap=lambda k: k, due=(1 / 2, 2, 1)),
}
def rhat(y, yo):
    for s, R in RHATF:
        if y < s * yo: return R

class C: pass
def ctx(row, n, M):
    c = C(); c.row = row; c.n = n; c.M = M = float(M); c.tau = M / (2 * n); c.yo = M / (2 * n - 1)
    if row == 'X6C': c.kmax = n
    else:
        R = RSF[row]; c.R = R; c.q = R['q']; c.kmax = n + R['dk']
        if R['ymf'] is None: c.ym = math.sqrt(M); c.klo = c.ym
        else: c.ym = R['ymf'] * c.yo; c.klo = R['klo'](c.yo)
        c.d = c.ym - c.q
    c.m0 = M ** (1 / 3); sig = math.sqrt(M / c.kmax); X = 1 / c.m0
    c.Ab = 1 + min(1 / sig, X / (1 - X))
    c.omp = min(((1 + 1 / sig) / M) ** (1 / 3), 1 / (c.m0 - 1)); c.sqM = math.sqrt(M)
    return c

def qsup(a0, a1, a2, X):
    v = max(a0, a0 + a1 * X + a2 * X * X)
    if a2 < 0:
        xs = -a1 / (2 * a2)
        if 0 < xs < X: v = max(v, a0 + a1 * xs + a2 * xs * xs)
    return v

def phis(c, t, y, extra):
    A = c.Ab; q = c.q; M = c.M; p = y - q
    P0 = A * A / t / t + A * A * t / M
    P1 = 1 - 2 * A * A * p / t / t + (2 * q - 1) * A / t + A * t * (2 * y - t - 2 * A * p) / M
    P2 = A * A * p * p / t / t - (2 * q - 1) * A * p / t + q * (q - 1) + A * t * (A * p * p - (2 * y - t) * p) / M + extra
    return P0, P1, P2

def f_val(c, t, y, extra, k, X):
    P0, P1, P2 = phis(c, t, y, extra)
    return qsup(k * P0, P1, P2 / k, X)

def case1(c, T, ns=60):
    if not (c.m0 <= c.d and c.Ab <= 2): return 9.
    X = 1 / T; w = -9.
    for k in (c.klo, c.kmax):
        w = max(w, f_val(c, c.m0, c.ym, c.R['cV'] * (k + c.R['kap']), k, X))
    if c.row != 'D3Y':
        for k in (c.klo, c.kmax): w = max(w, f_val(c, c.tau, c.ym, c.R['cq'] * c.ym, k, X))
        return w
    cap = c.R['cap']
    steps = [s * c.yo for s, _ in RHATF[:-1]]
    for k in (c.kmax, c.klo):
        hi = cap(k); ys = [c.ym + (hi - c.ym) * i / ns for i in range(ns + 1)] + [s for s in steps if c.ym < s < hi]
        for y in ys: w = max(w, f_val(c, c.tau, y, rhat(y, c.yo) * y, k, X))
    ka = max(c.klo, c.R['cinv'](c.ym))
    for i in range(ns + 1):
        k = ka + (c.kmax - ka) * i / ns; y = cap(k)
        w = max(w, f_val(c, c.tau, y, rhat(y, c.yo) * y, k, X))
    for s in steps:
        k = c.R['cinv'](s)
        if ka < k < c.kmax: w = max(w, f_val(c, c.tau, s, rhat(s, c.yo) * s, k, X))
    return w

def Psi(Z, tau): return tau * (Z - tau) if Z >= 2 * tau else Z * Z / 4

def case2(c, T, lam, q, kmax, ym, ymax, due, npieces=16, nu=40):
    """returns min slack (>= 0 means pass), normalised"""
    dmin, uu, e = due
    delta = lam + (1 - lam) * dmin; rho = lam / delta
    E = lam * (1 + q) + (1 - lam) * (e + 1); U = lam + (1 - lam) * uu; b = E - U / 2
    A = c.Ab; M = c.M; tau = c.tau; m0 = c.m0; s = c.sqM
    Yb = lambda y: A * (T * kmax + q - y)
    Zb = lambda y: Yb(y) + 2 * rho * y
    worst = 9.
    for j in range(npieces):
        ya = ym + (ymax - ym) * j / npieces; yb = ym + (ymax - ym) * (j + 1) / npieces
        if Yb(ya) <= m0: continue
        th = Psi(max(Zb(ya), Zb(yb)), tau) / (2 * M)
        if th >= 1: return -9.
        yh = min(tau, Yb(ya))
        worst = min(worst, (delta * math.sqrt(M / yh) * (1 - rho * yh * yb / M) - E) / E)
        top = min(tau, Yb(ya) / 2)
        if top >= m0:
            for y in (ya, yb):
                Y, Z = Yb(y), Zb(y)
                for i in range(nu + 1):
                    u = math.sqrt(m0 + (top - m0) * i / nu)
                    G = delta * (s * u - Z * u ** 3 / (2 * s) + u ** 5 / (2 * s)) - (U / 2) * Y - b * u * u
                    worst = min(worst, G / (s * u))
        if tau <= Yb(ya) / 2:
            for y in (ya, yb):
                th = Psi(Zb(y), tau) / (2 * M)
                Gt = delta * (1 - th) * math.sqrt(M * tau) - (U / 2) * Yb(y) - b * tau
                worst = min(worst, Gt / math.sqrt(M * tau))
    return worst

def case2_row(c, T, lam):
    R = c.R; kmax = c.kmax
    return case2(c, T, lam, c.q, kmax, c.ym, min(R['cap'](kmax), T * kmax + c.q), R['due'])

def x6c(c, T, nu=60):
    n = c.n; M = c.M; A = c.Ab; tau = c.tau; m0 = c.m0; s = c.sqM
    if not (tau * tau >= 2 * n and m0 <= tau): return -9.
    w = 9.
    for t in (tau, m0):
        v = n * (A * A / t / t + A * A * t / M) + max(0., 1 - A / t - A * t * t / M) / T
        w = min(w, 1 - v)
    M1 = n * n
    w = min(w, 1 - (1 + 3 * M1 / (2 * n * (M1 ** (1 / 3) - 1) ** 2) / (1 - c.omp) + A * M1 / (2 * n * n)) / T)
    Yh = T * n * A; th = Psi(Yh, tau) / (2 * M)
    if th >= 1: return -9.
    top = min(tau, Yh / 2)
    if top >= m0:
        for i in range(nu + 1):
            u = math.sqrt(m0 + (top - m0) * i / nu)
            G = s * u - Yh * u ** 3 / (2 * s) + u ** 5 / (2 * s) - Yh / 2 - u * u / 2
            w = min(w, G / (s * u))
    if tau <= Yh / 2:
        w = min(w, (math.sqrt(M * tau) * (1 - th) - Yh / 2 - tau / 2) / math.sqrt(M * tau))
    return w

TGRID = [j / 100 for j in range(150, 451)]
TGRIDX = [j / 100 for j in range(110, 451)]
LGRID = [i / 8 for i in range(9)]

def search_row(row, n, M, maxpts=8, quick=False):
    """candidate (T, lam) grid points sorted by float margin (best first); quick: stop after maxpts found,
       trying T in order of decreasing Case-1 margin"""
    c = ctx(row, n, M)
    if quick and row != 'X6C':
        c1 = [(1 - case1(c, T), j, T) for j, T in zip(range(150, 451), TGRID)]
        c1 = sorted([p for p in c1 if p[0] > 0], reverse=True)
        out = []
        for m1, j, T in c1:
            for i in (8, 7, 6, 5, 4, 3, 2, 1, 0):
                if case2_row(c, T, LGRID[i]) >= 0:
                    out.append((j, i))
                    if len(out) >= maxpts: return out
        return out
    if row == 'X6C':
        pts = [(x6c(c, T), j) for j, T in zip(range(110, 451), TGRIDX)]
        pts = [p for p in pts if p[0] > 0]; pts.sort(reverse=True)
        return [(j, None) for _, j in pts[:maxpts]]
    cands = []
    for j, T in zip(range(150, 451), TGRID):
        m1 = 1 - case1(c, T)
        if m1 <= 0: continue
        for i, lam in enumerate(LGRID):
            m2 = case2_row(c, T, lam)
            if m2 >= 0: cands.append((min(m1, m2 + 1e-12), j, i))
    cands.sort(reverse=True)
    return [(j, i) for _, j, i in cands[:maxpts]]
