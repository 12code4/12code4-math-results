# Certified failure of the rows' sufficient conditions at every grid point (T = j/100, lam = i/8) at a given (n, M0).
# Failure at (T, lam) := certified failure of Case 1 at T, or of Case 2 at (T, lam) (some sub-condition of an
# active piece), or of a side condition. Point evaluations with interval lower bounds (true value >= lo).
import sys, time
from fractions import Fraction as F
import rows
from rows import V, I, root, LT, LE, P, rhat_of

def neg_point(p, ua, ub, tries=4096):
    """search a point u in [ua, ub] with p(u) certified < 0 (grid then refine around the min)"""
    if ua > ub: return False
    N = 64; best = None
    for _ in range(6):
        pts = [ua + (ub - ua) * F(i, N) for i in range(N + 1)]
        vals = [(p.at(u).hi, u) for u in pts]
        v, u = min(vals)
        if v < 0: return True
        w = (ub - ua) / N
        ua, ub = max(ua, u - w), min(ub, u + w)
    return False

def case1_fail_D3Y(c, T, ns=80):
    T = F(T); X = 1 / T
    if rows.case1_side(c) is False: return 'S'
    for k, ub, lo_at_X, a0, a1, a2 in rows.c1_m0(c, T):
        # lower bound at x = 1/T and at the vertex
        if lo_at_X >= 1: return 'm0'
        if a2.hi < 0:
            xs = -a1.mid() / (2 * a2.mid())
            if 0 < xs < X and (a0 + a1 * xs + a2 * xs * xs).lo >= 1: return 'm0v'
    cap = c.R['cap']; kmax = F(c.kmax); klo = c.klo
    def val(y, k):
        R = rhat_of(c, y)
        Phi0, Phi1, Phi2 = rows.d3y_tau_polys(c, R)
        a0 = k * Phi0; a1 = Phi1.at(y); a2 = Phi2.at(y) / k
        best = (a0 + a1 * X + a2 * X * X).lo
        if a2.hi < 0:
            xs = -a1.mid() / (2 * a2.mid())
            if 0 < xs < X: best = max(best, (a0 + a1 * xs + a2 * xs * xs).lo)
        return best
    steps = [s * c.yo for s, _ in rows.RHAT[:-1]]
    for k in (kmax, klo):
        hi = cap(k)
        ys = [c.ym + (hi - c.ym) * F(i, ns) for i in range(ns + 1)] + [s for s in steps if c.ym <= s <= hi]
        for y in ys:
            if val(y, k) >= 1: return 'tauF1' if k == kmax else 'tauF2'
    ka = max(klo, c.R['cap_inv'](c.ym))
    ks = [ka + (kmax - ka) * F(i, ns) for i in range(ns + 1)] + \
         [c.R['cap_inv'](s) for s in steps if ka <= c.R['cap_inv'](s) <= kmax]
    for k in ks:
        if val(cap(k), k) >= 1: return 'tauF3'
    return None

def case2_fail(c, T, lam, q, kmax, ym, ymax, due, npieces=16, only=None):
    T = F(T); lam = F(lam); dmin, uu, e = due
    delta = lam + (1 - lam) * dmin; rho = lam / delta
    E = lam * (1 + q) + (1 - lam) * (e + 1); U = lam + (1 - lam) * uu; b = E - U / 2
    A = c.Ab; M = c.M; tau = c.tau; m0 = c.m0
    def Yb(y): return A * (T * kmax + q - y)
    def Zb(y): return Yb(y) + 2 * rho * y
    for j in (range(npieces) if only is None else [only]):
        ya = ym + (ymax - ym) * F(j, npieces); yb = ym + (ymax - ym) * F(j + 1, npieces)
        if LT(m0, Yb(ya)) is not True: continue
        Zm = rows.vmax(Zb(ya), Zb(yb))
        if LT(rows.Psi(Zm, tau) / (2 * M), 1) is False: return 'i'
        yh = rows.vmin(tau, Yb(ya))
        if LE(E, delta * root(M / yh, 2) * (1 - rho * yh * yb / M)) is False: return 'ii'
        top = rows.vmin(tau, Yb(ya) / 2)
        if LE(m0, top) is True:
            ua = root(m0, 2).hi; ub = root(top, 2).lo
            for y in (ya, yb):
                if neg_point(rows.G_poly(c, delta, Yb(y), Zb(y), U, b), ua, ub): return 'iii'
        if LE(tau, Yb(ya) / 2) is True:
            for y in (ya, yb):
                th = rows.Psi(Zb(y), tau) / (2 * M)
                Gt = delta * (1 - th) * root(M * tau, 2) - (U / 2) * Yb(y) - b * tau
                if LT(Gt, 0) is True: return 'iv'
    return None


import math, fl
def case2_fail_fast(c, cf, T, lam, q, kmax, ym, ymax, due, npieces=16):
    """float locate candidate failing spots, then certify exactly; fall back to the exact scan"""
    Tf = float(T); lf = float(lam); dmin, uu, e = [float(x) for x in due]
    delta = lf + (1 - lf) * dmin; rho = lf / delta
    E = lf * (1 + q) + (1 - lf) * (e + 1); U = lf + (1 - lf) * uu; b = E - U / 2
    A = cf.Ab; M = cf.M; tau = cf.tau; m0 = cf.m0; s = cf.sqM
    kf = float(kmax); ymf = float(ym); yMf = float(ymax)
    Yb = lambda y: A * (Tf * kf + q - y); Zb = lambda y: Yb(y) + 2 * rho * y
    cands = []
    for j in range(npieces):
        ya = ymf + (yMf - ymf) * j / npieces; yb = ymf + (yMf - ymf) * (j + 1) / npieces
        if Yb(ya) <= m0: continue
        th = fl.Psi(max(Zb(ya), Zb(yb)), tau) / (2 * M)
        if th >= 1: cands.append((-1, 'i', j)); continue
        yh = min(tau, Yb(ya))
        v = delta * math.sqrt(M / yh) * (1 - rho * yh * yb / M) - E
        if v < 0: cands.append((v / E, 'ii', j))
        top = min(tau, Yb(ya) / 2)
        if top >= m0:
            for yi, y in enumerate((ya, yb)):
                Y, Z = Yb(y), Zb(y); best = None
                for i in range(201):
                    u = math.sqrt(m0 + (top - m0) * i / 200)
                    G = delta * (s * u - Z * u ** 3 / (2 * s) + u ** 5 / (2 * s)) - (U / 2) * Y - b * u * u
                    if best is None or G < best[0]: best = (G, i)
                if best[0] < 0: cands.append((best[0] / s, 'iii', j))
        if tau <= Yb(ya) / 2:
            for y in (ya, yb):
                th = fl.Psi(Zb(y), tau) / (2 * M)
                Gt = delta * (1 - th) * math.sqrt(M * tau) - (U / 2) * Yb(y) - b * tau
                if Gt < 0: cands.append((Gt / math.sqrt(M * tau), 'iv', j))
    cands.sort()
    for _, kind, j in cands[:6]:
        r = case2_fail(c, T, lam, q, kmax, ym, ymax, due, npieces, only=j)
        if r: return r
    return None

def fail_all_D3Y(n, M0):
    c = rows.Ctx('D3Y', n, M0); cf = fl.ctx('D3Y', n, float(M0)); out = {}; notf = []
    for j in range(150, 451):
        T = F(j, 100)
        r1 = case1_fail_D3Y(c, T)
        if r1: out['C1:' + r1] = out.get('C1:' + r1, 0) + 9; continue
        kmax = F(c.kmax); ymax = min(c.R['cap'](kmax), T * kmax + c.q)
        for i in range(9):
            r2 = case2_fail_fast(c, cf, T, F(i, 8), c.q, kmax, c.ym, ymax, c.R['due'])
            if not r2: r2 = case2_fail(c, T, F(i, 8), c.q, kmax, c.ym, ymax, c.R['due'])
            if r2: out['C2:' + r2] = out.get('C2:' + r2, 0) + 1
            else: notf.append((j, i))
    return out, notf

def x6c_fail(c, T):
    T = F(T); n = c.n; M = c.M; A = c.Ab; tau = I(c.tau); m0 = c.m0
    if LE(2 * n, tau.sq()) is False or LE(m0, tau) is False: return 'side'
    for t in (tau, m0):
        v1 = n * (A.sq() / t.sq() + A.sq() * t / M)
        w = 1 - A / t - A * t.sq() / M
        w = V(max(w.lo, 0), max(w.hi, 0), exact=True)
        if (v1 + w / T).lo >= 1: return 'A'
    M1 = F(n * n); M113 = root(M1, 3)
    term = 3 * M1 / (2 * n * (M113 - 1).sq()) / (1 - c.omp)
    if ((1 + term + A * M1 / (2 * n * n)) / T).lo >= 1: return 'B'
    Yh = T * n * A; th = rows.Psi(Yh, c.tau) / (2 * M)
    if LT(th, 1) is False: return 'C2i'
    top = rows.vmin(c.tau, Yh / 2)
    if LE(m0, top) is True:
        g = rows.G_poly(c, I(1), Yh, Yh, I(1), I(F(1, 2)))
        if neg_point(g, root(m0, 2).hi, root(top, 2).lo): return 'C2G'
    if LE(c.tau, Yh / 2) is True:
        Gt = root(M * c.tau, 2) * (1 - th) - Yh / 2 - F(c.tau) / 2
        if LT(Gt, 0) is True: return 'C2end'
    return None

def fail_all_X6C(n, M0):
    c = rows.Ctx('X6C', n, M0); out = {}; notf = []
    for j in range(110, 451):
        r = x6c_fail(c, F(j, 100))
        if r: out[r] = out.get(r, 0) + 1
        else: notf.append(j)
    return out, notf

if __name__ == '__main__':
    row = sys.argv[1]; c = F(sys.argv[2]); n = int(sys.argv[3])
    t0 = time.time()
    out, notf = (fail_all_D3Y if row == 'D3Y' else fail_all_X6C)(n, c * n * n)
    tot = sum(out.values())
    print(row, c, n, 'certified FAIL at %d grid points; not certified: %d %s; parts %s (%.0fs)'
          % (tot, len(notf), notf[:10], out, time.time() - t0), flush=True)
