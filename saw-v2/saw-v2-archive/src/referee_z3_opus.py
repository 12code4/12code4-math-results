"""Independent referee re-implementation (does NOT import the lab code).

Green function: mpmath (dps 30), Gauss-Legendre panels in u in [0,1] and in v = log u
on [0, VMAX], asymptotic-series tail beyond U = e^VMAX.  Two node counts compared.
Edge Green function: own Fourier/Sherman-Morrison derivation (see review note);
checked against the defining relation G = I + z B G.
Taboo: Schur complement over ALL 2d|A| states with head in A (not the 'entering' set).
Automaton: d=3 unlumped window automaton (actual step vectors); d=4 lumped by brute
force min over the full hyperoctahedral group.
Rigorous layer (d=3): mpmath.iv for the Schur complements (preconditioned interval
Gaussian elimination), exact Fraction Collatz-Wielandt, iv for the final formula.
Green values enter the interval layer as [c - DELTA, c + DELTA] (DELTA justified by
node doubling + Watson; this step is high-precision, not interval-certified).
"""
import itertools, sys, time
from fractions import Fraction
import numpy as np
import mpmath as m
from mpmath.calculus.quadrature import GaussLegendre

m.mp.dps = 30
m.iv.dps = 30

def lo(x):
    return m.mpf(x._mpi_[0])

def hi(x):
    return m.mpf(x._mpi_[1])
DELTA = m.mpf('1e-18')


def green_table(d, R, deg=4, VMAX=14):
    gl = GaussLegendre(m.mp)
    nodes = gl.calc_nodes(deg, m.mp.prec)
    panels = [('u', m.mpf(0), m.mpf('0.5')), ('u', m.mpf('0.5'), m.mpf(1))]
    v = m.mpf(0)
    while v < VMAX:
        panels.append(('v', v, v + m.mpf('0.5')))
        v += m.mpf('0.5')
    pts = []  # (u, weight in du)
    for kind, a, b in panels:
        h = (b - a) / 2
        for x, w in nodes:
            t = a + h * (x + 1)
            if kind == 'u':
                pts.append((t, w * h))
            else:
                u = m.exp(t)
                pts.append((u, w * h * u))
    f = [[m.besseli(n, u) * m.exp(-u) for n in range(R + 1)] for u, _ in pts]
    U = m.exp(m.mpf(VMAX))

    def asym(n, M=8):
        mu = 4 * n * n
        c = [m.mpf(1)]
        for j in range(1, M):
            c.append(c[-1] * (-(mu - (2 * j - 1) ** 2)) / (j * 8))
        return c  # e^-u I_n(u) ~ (2 pi u)^-1/2 sum c_j u^-j

    keys = []
    def rec(pre, mx, left, slots):
        if slots == 0:
            keys.append(tuple(pre)); return
        for a in range(min(mx, left), -1, -1):
            rec(pre + [a], a, left - a, slots - 1)
    rec([], R, R, d)
    C = {}
    for key in keys:
        s = m.fsum(w * m.fprod(fv[n] for n in key) for (u, w), fv in zip(pts, f))
        # tail: prod of series, integrate u^{-d/2-j}
        poly = [m.mpf(1)]
        for n in key:
            c = asym(n)
            new = [m.mpf(0)] * (len(poly) + len(c) - 1)
            for i, p in enumerate(poly):
                for j, q in enumerate(c):
                    new[i + j] += p * q
            poly = new[:10]
        pref = (2 * m.pi) ** (-m.mpf(d) / 2)
        tail = pref * m.fsum(cj * U ** (1 - m.mpf(d) / 2 - j) / (m.mpf(d) / 2 - 1 + j)
                             for j, cj in enumerate(poly))
        C[key] = d * (s + tail)
    return C


def dirs_of(d):
    out = []
    for i in range(d):
        for s in (1, -1):
            v = [0] * d; v[i] = s; out.append(tuple(v))
    return out


class Edge:
    """G_ab(x): NRW walks from state (h,a) to (h+x,b), z = 1/(2d-1)."""
    def __init__(self, d, C, num=m.mpf):
        self.d, self.C = d, C
        q = 2 * d - 1
        self.z = z = num(1) / q
        self.K = z / ((1 - z * z) * (1 + q * z * z))
        self.dirs = dirs_of(d)

    def c(self, x):
        return self.C[tuple(sorted(map(abs, x), reverse=True))]

    def G(self, a, b, x):
        z = self.z
        sub = lambda p, q: tuple(i - j for i, j in zip(p, q))
        add = lambda p, q: tuple(i + j for i, j in zip(p, q))
        v = self.K * (self.c(sub(x, b)) - z * self.c(x) - z * self.c(add(sub(x, b), a))
                      + z * z * self.c(add(x, a)))
        if a == b and not any(x):
            v += 1 / (1 - z * z)
        if b == tuple(-t for t in a) and x == b:
            v -= z / (1 - z * z)
        return v


def check_relation(E, pts):
    """max |G_ab(x) - delta - z sum_{c != -a} G_cb(x - c)| over sample points."""
    worst = 0
    for a in E.dirs:
        for b in E.dirs:
            for x in pts:
                lhs = E.G(a, b, x)
                rhs = (1 if (a == b and not any(x)) else 0)
                for c in E.dirs:
                    if c == tuple(-t for t in a):
                        continue
                    # first step from (h,a) goes to (h+c, c)
                    rhs += E.z * E.G(c, b, tuple(i - j for i, j in zip(x, c)))
                worst = max(worst, abs(lhs - rhs))
    return worst


def loop_weights_mp(E, A):
    """mp (non-interval) C~^{A,e} for e not in A; Schur over all head-in-A states."""
    d = E.d; dirs = E.dirs; O = (0,) * d
    Aset = set(A)
    K = [(h, a) for h in A for a in dirs]
    Ust = [(f, f) for f in dirs if f not in Aset]
    V = [(O, b) for b in dirs]
    g = lambda s, t: E.G(s[1], t[1], tuple(i - j for i, j in zip(t[0], s[0])))
    GUV = m.matrix([[g(s, t) for t in V] for s in Ust])
    if K:
        GUK = m.matrix([[g(s, t) for t in K] for s in Ust])
        GKK = m.matrix([[g(s, t) for t in K] for s in K])
        GKV = m.matrix([[g(s, t) for t in V] for s in K])
        GUV = GUV - GUK * (m.inverse(GKK) * GKV)
    out = {}
    for e in dirs:
        if e in Aset:
            continue
        bad = dirs.index(tuple(-t for t in e))
        s = m.fsum(GUV[i, j] for i in range(len(Ust)) for j in range(2 * d) if j != bad)
        out[e] = 1 + E.z * s
    return out


def iv_solve(Am, Bm):
    """Enclosure of Am^{-1} Bm, Am,Bm lists of lists of iv.mpf; preconditioned GE."""
    n = len(Am)
    mid = m.matrix([[ (lo(x) + hi(x)) / 2 for x in row] for row in Am])
    P = m.inverse(mid)
    Pi = [[m.iv.mpf(P[i, j]) for j in range(n)] for i in range(n)]
    M = [[sum((Pi[i][k] * Am[k][j] for k in range(n)), m.iv.mpf(0)) for j in range(n)] for i in range(n)]
    rhs = [[sum((Pi[i][k] * Bm[k][j] for k in range(n)), m.iv.mpf(0)) for j in range(len(Bm[0]))] for i in range(n)]
    for c in range(n):
        piv = M[c][c]
        assert lo(piv) > 0, 'pivot interval contains 0'
        for r in range(c + 1, n):
            f = M[r][c] / piv
            for j in range(c, n):
                M[r][j] = M[r][j] - f * M[c][j]
            rhs[r] = [x - f * y for x, y in zip(rhs[r], rhs[c])]
    X = [None] * n
    for r in range(n - 1, -1, -1):
        row = rhs[r]
        for j in range(r + 1, n):
            row = [x - M[r][j] * y for x, y in zip(row, X[j])]
        X[r] = [x / M[r][r] for x in row]
    return X


def loop_weights_iv(E, A):
    d = E.d; dirs = E.dirs; O = (0,) * d
    Aset = set(A)
    K = [(h, a) for h in A for a in dirs]
    Ust = [(f, f) for f in dirs if f not in Aset]
    V = [(O, b) for b in dirs]
    g = lambda s, t: E.G(s[1], t[1], tuple(i - j for i, j in zip(t[0], s[0])))
    GUV = [[g(s, t) for t in V] for s in Ust]
    if K:
        GUK = [[g(s, t) for t in K] for s in Ust]
        GKK = [[g(s, t) for t in K] for s in K]
        GKV = [[g(s, t) for t in V] for s in K]
        X = iv_solve(GKK, GKV)
        for i in range(len(Ust)):
            for j in range(2 * d):
                GUV[i][j] = GUV[i][j] - sum((GUK[i][k] * X[k][j] for k in range(len(K))), m.iv.mpf(0))
    out = {}
    for e in dirs:
        if e in Aset:
            continue
        bad = dirs.index(tuple(-t for t in e))
        s = sum((GUV[i][j] for i in range(len(Ust)) for j in range(2 * d) if j != bad), m.iv.mpf(0))
        out[e] = 1 + E.z * s
    return out


def group(d):
    out = []
    for perm in itertools.permutations(range(d)):
        for signs in itertools.product((1, -1), repeat=d):
            out.append((perm, signs))
    return out


def act(g, v):
    perm, signs = g
    w = [0] * len(v)
    for i in range(len(v)):
        w[perm[i]] = signs[i] * v[i]
    return tuple(w)


def window_positions(steps):
    """sites of the window relative to the current endpoint, excluding endpoint."""
    pos = [(0,) * len(steps[0])] if steps else []
    cur = pos[0] if steps else None
    for s in steps:
        cur = tuple(i + j for i, j in zip(cur, s))
        pos.append(cur)
    if not steps:
        return []
    end = pos[-1]
    return [tuple(i - j for i, j in zip(p, end)) for p in pos[:-1]]


def build_window(d, k, lump):
    dirs = dirs_of(d)
    G = group(d) if lump else None

    def canon(steps):
        if not lump:
            return tuple(steps)
        return min(tuple(act(g, s) for s in steps) for g in G)
    states = [()]
    idx = {(): 0}
    trans = []  # (i, j, step)
    i = 0
    while i < len(states):
        s = states[i]
        occ = set(window_positions(list(s)))
        for b in dirs:
            if b in occ:
                continue
            new = list(s) + [b]
            new = new[-k:]
            c = canon(new)
            if c not in idx:
                idx[c] = len(states); states.append(c)
            trans.append((i, idx[c], b))
        i += 1
    return states, trans


def weight_key(d, A, e, G):
    return min((tuple(sorted(act(g, a) for a in A)), act(g, e)) for g in G)


# ---------------------------------------------------------------- drivers
def run_hss(argv):
    t0 = time.time()
    d = 3
    R = int(sys.argv[1]) if len(sys.argv) > 1 else 7
    C4 = green_table(d, R, deg=4)
    C5 = green_table(d, R, deg=5, VMAX=15) if len(sys.argv) < 3 else C4
    diff = max(abs(C4[k] - C5[k]) for k in C4)
    w = m.sqrt(6) / (32 * m.pi ** 3) * m.gamma(m.mpf(1) / 24) * m.gamma(m.mpf(5) / 24) * m.gamma(m.mpf(7) / 24) * m.gamma(m.mpf(11) / 24)
    print(f'd=3 Green: {len(C5)} keys, max |deg4-deg5| = {m.nstr(diff, 3)}, C(0) = {m.nstr(C5[(0,0,0)], 22)}, Watson-C(0) = {m.nstr(C5[(0,0,0)] - w, 3)}  [{time.time()-t0:.1f}s]')
    for key in [(1,0,0), (1,1,0), (2,1,0), (5,0,0)]:
        if sum(key) <= R:
            print('  C', key, m.nstr(C5[key], 16))
    E = Edge(d, C5)
    pts = [(0,0,0), (1,0,0), (0,-1,0), (1,1,0), (2,0,1), (-1,2,0)]
    print('relation G = I + zBG: max residual', m.nstr(check_relation(E, pts), 3))
    # HSS (2~,k) worst case, k = 1..3
    def saw_sites(k):
        dirs = dirs_of(d); res = []
        def rec(path):
            if len(path) == k + 1:
                # backbone ... w(j-k) .. w(j-1), w(j) = path[-1]; taboo relative to w(j)
                end = path[-1]
                res.append([tuple(i - j for i, j in zip(p, end)) for p in path[:-1]]); return
            for s in dirs:
                nx = tuple(i + j for i, j in zip(path[-1], s))
                if nx not in path:
                    rec(path + [nx])
        rec([(0,0,0)])
        return res
    G48 = group(3)
    for k in (1, 2, 3):
        seen = {}
        for A in saw_sites(k):
            key = min(tuple(sorted(act(g, a) for a in A)) for g in G48)
            if key not in seen:
                seen[key] = max(loop_weights_mp(E, list(key)).values())
        mx = max(seen.values())
        print(f'  HSS (2~,{k}) worst case: 5/max = {m.nstr(5/mx, 10)}')
    print(f'[{time.time()-t0:.1f}s]')

def run_cert3(argv):
    t0 = time.time()
    d = 3
    k, p = int(sys.argv[1]), int(sys.argv[2])
    R = k + 3
    C = green_table(d, R, deg=4)
    Civ = {key: m.iv.mpf([v - DELTA, v + DELTA]) for key, v in C.items()}
    E = Edge(d, Civ, num=m.iv.mpf)
    states, trans = build_window(d, k, lump=False)
    G48 = group(d)
    cache = {}
    wup, wmid = [], []
    for (i, j, b) in trans:
        A = window_positions(list(states[i]))
        key = weight_key(d, A, b, G48)
        if key not in cache:
            Ak, ek = key
            ws = loop_weights_iv(E, list(Ak))
            cache[key] = ws[ek]
        w = cache[key]
        man, ex = hi(w).man_exp
        wup.append(Fraction(int(man)) * Fraction(2) ** int(ex))
        wmid.append(float((lo(w) + hi(w)) / 2))
    n = len(states)
    maxrad = max(float(hi(cache[x]) - lo(cache[x])) for x in cache)
    print(f'k={k}: {n} unlumped states, {len(trans)} transitions, {len(cache)} weight orbits, max weight width {maxrad:.2e} [{time.time()-t0:.1f}s]')
    src = np.array([t[0] for t in trans]); dst = np.array([t[1] for t in trans])
    vals = np.array(wmid) ** p
    x = np.ones(n)
    for _ in range(20000):
        y = np.bincount(src, weights=vals * x[dst], minlength=n) + 0.5 * x
        y = np.maximum(y / y.max(), 1e-200)
        if np.max(np.abs(y - x) / y) < 1e-15:
            x = y; break
        x = y
    xf = [Fraction(float(v)) for v in x]
    Wp = [w ** p for w in wup]
    Tx = [Fraction(0)] * n
    for (s, t, b), wp in zip(trans, Wp):
        Tx[s] += wp * xf[t]
    lam = max(Tx[s] / xf[s] for s in range(n))
    lam_iv = m.iv.mpf(lam.numerator) / lam.denominator
    bound = 5 * m.iv.exp(m.iv.log(m.iv.mpf(5) / lam_iv) / (p - 1))
    print(f'  p={p}: lambda_p <= {float(lam):.12f} (exact CW); mu >= {m.nstr(lo(bound), 12)}  [{time.time()-t0:.1f}s]')

def run_float(argv):
    t0 = time.time()
    d, k, p = int(sys.argv[1]), int(sys.argv[2]), float(sys.argv[3])
    R = k + 3
    C = green_table(d, R, deg=4)
    Cf = {key: float(v) for key, v in C.items()}
    print(f'd={d}: C(0) = {m.nstr(C[(0,)*d], 16)}  [{time.time()-t0:.1f}s]')
    E = Edge(d, Cf, num=float)
    dirs = E.dirs
    states, trans = build_window(d, k, lump=True)
    print(f'  {len(states)} lumped states, {len(trans)} transitions [{time.time()-t0:.1f}s]')
    O = (0,) * d
    
    def wts(A):
        Aset = set(A)
        K = [(h, a) for h in A for a in dirs]
        U = [(f, f) for f in dirs if f not in Aset]
        V = [(O, b) for b in dirs]
        g = lambda s, t: E.G(s[1], t[1], tuple(i - j for i, j in zip(t[0], s[0])))
        M = np.array([[g(s, t) for t in V] for s in U])
        if K:
            GUK = np.array([[g(s, t) for t in K] for s in U])
            GKK = np.array([[g(s, t) for t in K] for s in K])
            GKV = np.array([[g(s, t) for t in V] for s in K])
            M = M - GUK @ np.linalg.solve(GKK, GKV)
        out = {}
        for e in dirs:
            if e in Aset: continue
            bad = dirs.index(tuple(-t for t in e))
            out[e] = 1 + E.z * (M.sum() - M[:, bad].sum())
        return out
    W = {}
    w = []
    for (i, j, b) in trans:
        if i not in W:
            W[i] = wts(window_positions(list(states[i])))
        w.append(W[i][b])
    w = np.array(w)
    n = len(states)
    src = np.array([t[0] for t in trans]); dst = np.array([t[1] for t in trans])
    def lam(p):
        vals = w ** p
        x = np.ones(n)
        for _ in range(50000):
            y = np.bincount(src, weights=vals * x[dst], minlength=n) + 0.5 * x
            y = np.maximum(y / y.max(), 1e-250)
            if np.max(np.abs(y - x) / y) < 1e-15:
                x = y; break
            x = y
        return float(np.max(np.bincount(src, weights=vals * x[dst], minlength=n) / x))
    b = 2 * d - 1
    L = lam(p)
    print(f'  p={p}: lambda_p ~ {L:.12f}; bound ~ {b * (b / L) ** (1 / (p - 1)):.10f}; lambda_1 = {lam(1.0):.6f}; rho_count = {lam(0.0):.6f} [{time.time()-t0:.1f}s]')


if __name__ == '__main__':
    # python referee_z3_opus.py hss 7 x | cert3 K P | float D K P
    cmd, rest = sys.argv[1], sys.argv[2:]
    sys.argv = [sys.argv[0]] + rest
    {'hss': run_hss, 'cert3': run_cert3, 'float': run_float}[cmd](rest)
