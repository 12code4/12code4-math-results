# Referee's own exact checker (Fraction intervals, outward dyadic rounding 2^-96, exact integer roots) for
#   rows D_qL (q = 1, 2, 3: D1L, D2cL, D2nL, D3Lv) = (C1Q) + (C2J)          [band070 note §3]
#   row D3Y = D3Lv with (C1Y-sigma) in Case 1 and the VV3 cap               [lower060 note §2-§3]
#   row X6C = (A) + (B) + (C2J, q = 0)                                       [lower060 note §4]
# Written from the notes' statements only (not from the authors' code). Interval lib: earlier referee's ivx.py.
# All conditions are evaluated at M0 (any rational), exactly as stated; M0 = c n^2 or M0 = M per work-list point.
import math
from fractions import Fraction as F
from ivx import V, root, vmin, vmax, LT, LE, AND

def I(x): return V.of(x)
def ceilF(x): return -((-x.numerator) // x.denominator)

# ---------------------------------------------------------------- polynomials with interval coefficients
class P:
    """polynomial in one variable, coefficients V (index = degree)"""
    def __init__(s, c): s.c = [I(a) for a in c]
    def __add__(s, o):
        o = o if isinstance(o, P) else P([o]); m = max(len(s.c), len(o.c))
        return P([(s.c[i] if i < len(s.c) else I(0)) + (o.c[i] if i < len(o.c) else I(0)) for i in range(m)])
    __radd__ = __add__
    def __neg__(s): return P([-a for a in s.c])
    def __sub__(s, o): return s + (-(o if isinstance(o, P) else P([o])))
    def __rsub__(s, o): return (o if isinstance(o, P) else P([o])) - s
    def __mul__(s, o):
        if not isinstance(o, P): return P([a * o for a in s.c])
        r = [I(0)] * (len(s.c) + len(o.c) - 1)
        for i, a in enumerate(s.c):
            for j, b in enumerate(o.c): r[i + j] = r[i + j] + a * b
        return P(r)
    __rmul__ = __mul__
    def at(s, x):
        x = I(x); r = I(0)
        for a in reversed(s.c): r = r * x + a
        return r
    def taylor(s, x0):
        """coefficients of p(x0 + h) in h (intervals), by repeated synthetic division"""
        c = list(s.c); out = []
        x0 = I(x0)
        while c:
            r = I(0); q = []
            for a in reversed(c):
                r = r * x0 + a; q.append(r)
            q.reverse()  # q[0] = p(x0), q[1:] = quotient coefficients
            out.append(q[0]); c = q[1:]
        return out
    def box(s, a, b):
        """enclosure of {p(x): x in [a, b]} via Taylor form at the midpoint (a, b rational)"""
        a = F(a); b = F(b); m = (a + b) / 2; r = (b - a) / 2
        t = s.taylor(m); res = t[0]
        for j in range(1, len(t)):
            hj = V(-(r ** j), r ** j, exact=True) if j % 2 else V(0, r ** j, exact=True)
            res = res + t[j] * hj
        return res

def Y_POLY(): return P([0, 1])

def qsup_upper(a0, a1, a2, X):
    """upper bound of sup_{0<=x<=X} a0+a1 x+a2 x^2 with interval coefficients (x >= 0 so upper coeffs)"""
    A, B, C = a0.hi, a1.hi, a2.hi
    vals = [A, A + B * X + C * X * X]
    if C < 0:
        xs = -B / (2 * C)
        if 0 < xs < X: vals.append(A + B * xs + C * xs * xs)
    return max(vals)

def Psi(Z, tau):
    def ps(z): return tau * (z - tau) if z >= 2 * tau else z * z / 4
    Z = I(Z); return V(ps(Z.lo), ps(Z.hi), exact=True)   # Psi continuous nondecreasing on Z >= 0

def hall(name, n, M):
    a = 2 * n - 1
    if name == 'HSL': return M ** 3 >= 2 * n * a ** 4 and M ** 2 >= 8 * n * a ** 2
    if name == 'Ch': return M ** 3 >= 8 * n ** 3 * a ** 2
    if name == 'S1': return M ** 2 >= 2 * n * a ** 2
    raise ValueError(name)

# ---------------------------------------------------------------- row parameters
RS = {
    # q, kmax-n, ym/yo, klo(yo), c_q, c_V, kappa, cap(k), (dmin,u,e), hall
    'D3Y':  dict(q=3, dk=1, ymf=3, klo=lambda yo: F(8, 3) * yo - 6, cq=None, cV=F(10, 11), kap=6,
                 cap=lambda k: F(31, 22) * (k + 6), cap_inv=lambda y: F(22, 31) * y - 6, due=(F(4, 15), 8, 7), hall='HSL'),
    'D3Lv': dict(q=3, dk=1, ymf=3, klo=lambda yo: F(8, 3) * yo - 6, cq=F(20, 31), cV=F(20, 21), kap=5,
                 cap=lambda k: F(31, 21) * (k + 5), due=(F(4, 15), 8, 7), hall='HSL'),
    'D2nL': dict(q=2, dk=3, ymf=2, klo=lambda yo: 2 * yo - 2, cq=F(2, 5), cV=F(1, 2), kap=2,
                 cap=lambda k: F(5, 4) * (k + 2), due=(F(1, 3), 4, 3), hall='HSL'),
    'D2cL': dict(q=1, dk=3, ymf=2, klo=lambda yo: 2 * yo, cq=F(0), cV=F(0), kap=0,
                 cap=lambda k: k, due=(F(1, 2), 2, 1), hall='Ch'),
    'D1L':  dict(q=1, dk=1, ymf=None, klo=None, cq=F(0), cV=F(0), kap=0,
                 cap=lambda k: k, due=(F(1, 2), 2, 1), hall='S1'),
}
RHAT = [(F(29, 8), F(11, 25)), (F(19, 4), F(16, 29)), (F(31, 6), F(12, 19)), (None, F(20, 31))]

class Ctx:
    def __init__(s, row, n, M0):
        s.row = row; s.n = n; M0 = F(M0); s.M = M0
        s.tau = M0 / (2 * n); s.yo = M0 / (2 * n - 1)
        if row == 'X6C':
            s.kmax = n
        else:
            R = RS[row]; s.R = R; s.q = R['q']; s.kmax = n + R['dk']
            if R['ymf'] is None:   # D1L: y_m = k_lo = rational lower bound of sqrt(M0)  (valid, see notes)
                s.ym = root(M0, 2).lo; s.klo = s.ym
            else:
                s.ym = R['ymf'] * s.yo; s.klo = R['klo'](s.yo)
            s.d = s.ym - s.q
        s.M13 = root(M0, 3); s.m0 = s.M13
        sig = root(M0 / s.kmax, 2); X = 1 / s.M13
        s.eta = vmin(1 / sig, X / (1 - X))
        s.Ab = 1 + s.eta
        om = root((1 + 1 / sig) / M0, 3)
        s.omp = vmin(om, 1 / (s.M13 - 1))
        s.sqM = root(M0, 2)

# ---------------------------------------------------------------- Case 1, D_qL / D3Y
def phi_polys(c, t, extra2):
    """Phi_t = Phi0 + Phi1(y) xi + Phi2(y) xi^2 for the tau-type expression with y-dependence (p = y - q):
       xi + A^2 w^2/t^2 + (2q-1) A w xi/t + q(q-1) xi^2 + A w t (A w + (2y - t) xi)/M + extra2(y) xi^2,
       w = 1 - p xi. Returns (Phi0 (V), Phi1 (P in y), Phi2 (P in y))."""
    A = c.Ab; q = c.q; M = c.M; t = I(t)
    y = Y_POLY(); p = y - q
    Phi0 = A.sq() / t.sq() + A.sq() * t / M
    Phi1 = P([1]) - p * (2 * A.sq() / t.sq()) + (2 * q - 1) * A / t + (y * 2 - t - p * (2 * A)) * (A * t / M)
    Phi2 = (p * p) * (A.sq() / t.sq()) - p * ((2 * q - 1) * A / t) + q * (q - 1) \
        + ((p * p) * A - (y * 2 - t) * p) * (A * t / M) + extra2
    return Phi0, Phi1, Phi2

def case1_side(c):
    return AND(LE(c.m0, c.d), LE(c.Ab, 2))

def c1_m0(c, T, mode='pass'):
    """m0-branch at k in {klo, kmax}; returns list of (k, upper bound of sup, lower bound of value at x=1/T)"""
    X = 1 / F(T); out = []
    for k in (c.klo, F(c.kmax)):
        Phi0, Phi1, Phi2 = phi_polys(c, c.m0, P([c.R['cV'] * (k + c.R['kap'])]))
        a0 = k * Phi0; a1 = Phi1.at(c.ym); a2 = Phi2.at(c.ym) / k
        out.append((k, qsup_upper(a0, a1, a2, X), (a0 + a1 * X + a2 * X * X).lo, a0, a1, a2))
    return out

def c1_tau_DqL(c, T):
    X = 1 / F(T); out = []
    Phi0, Phi1, Phi2 = phi_polys(c, c.tau, P([c.R['cq'] * c.ym]))
    for k in (c.klo, F(c.kmax)):
        a0 = k * Phi0; a1 = Phi1.at(c.ym); a2 = Phi2.at(c.ym) / k
        out.append((k, qsup_upper(a0, a1, a2, X), (a0 + a1 * X + a2 * X * X).lo))
    return out

def case1_DqL(c, T):
    if case1_side(c) is not True: return None
    for r in c1_m0(c, T) + c1_tau_DqL(c, T):
        if not r[1] < 1: return None
    return True

# ---- D3Y tau-branch with R-hat(y/yo) and the families F1, F2, F3
def rhat_pieces(c, ya, yb):
    """split [ya, yb] at the R-hat steps s*yo; list of (a, b, R) with R the R-hat value on [a, b)"""
    pts = [ya] + [s * c.yo for s, _ in RHAT[:-1] if ya < s * c.yo < yb] + [yb]
    return [(a, b, rhat_of(c, (a + b) / 2)) for a, b in zip(pts[:-1], pts[1:]) if b > a]

def rhat_of(c, y):
    for s, R in RHAT:
        if s is None or y < s * c.yo: return R

def d3y_tau_polys(c, R):
    y = Y_POLY()
    return phi_polys(c, c.tau, y * R)

def sup_family_y(c, T, k, ya, yb, maxbox=4000):
    """certified upper bound of sup over x in [0,1/T], y in [ya,yb] of k Phi_tau(x/k; y) (D3Y); bisection in y"""
    X = 1 / F(T); k = F(k); worst = F(-10 ** 9); nbox = 0
    for (a, b, R) in rhat_pieces(c, ya, yb):
        Phi0, Phi1, Phi2 = d3y_tau_polys(c, R)
        a0 = k * Phi0
        stack = [(a, b)]
        while stack:
            u, v = stack.pop(); nbox += 1
            if nbox > maxbox: return None
            b1 = Phi1.box(u, v); b2 = Phi2.box(u, v) / k
            ub = qsup_upper(a0, b1, b2, X)
            if ub < 1: worst = max(worst, ub); continue
            if v - u < F(1, 10 ** 9) * (1 + abs(v)):
                return None
            m = (u + v) / 2; stack += [(u, m), (m, v)]
    return worst

def sup_family_F3(c, T, ka, kb, maxbox=4000):
    """y = cap(k), k in [ka, kb]"""
    X = 1 / F(T); worst = F(-10 ** 9); nbox = 0
    cap = c.R['cap']
    # R-hat pieces in k: cap(k)/yo crosses s at k = cap_inv(s yo)
    cuts = sorted(set([ka, kb] + [c.R['cap_inv'](s * c.yo) for s, _ in RHAT[:-1] if ka < c.R['cap_inv'](s * c.yo) < kb]))
    kk = P([0, 1]); yk = P([F(31, 22) * 6, F(31, 22)])  # cap(k) as poly in k
    assert yk.at(1).lo <= cap(F(1)) <= yk.at(1).hi
    for a, b in zip(cuts[:-1], cuts[1:]):
        R = rhat_of(c, cap((a + b) / 2))
        Phi0, Phi1, Phi2 = d3y_tau_polys(c, R)
        # compose Phi1, Phi2 with y = cap(k)
        def comp(p):
            r = P([0]); pw = P([1])
            for coef in p.c: r = r + pw * coef; pw = pw * yk
            return r
        Q1 = comp(Phi1); Q2 = comp(Phi2)
        stack = [(a, b)]
        while stack:
            u, v = stack.pop(); nbox += 1
            if nbox > maxbox: return None
            a0 = Phi0 * V(u, v, exact=True)
            b1 = Q1.box(u, v); b2 = Q2.box(u, v) * V(1 / v, 1 / u, exact=True)
            ub = qsup_upper(a0, b1, b2, X)
            if ub < 1: worst = max(worst, ub); continue
            if v - u < F(1, 10 ** 9) * (1 + abs(v)):
                return None
            m = (u + v) / 2; stack += [(u, m), (m, v)]
    return worst

def case1_D3Y(c, T, detail=False):
    if case1_side(c) is not True: return None
    for r in c1_m0(c, T):
        if not r[1] < 1: return None
    cap = c.R['cap']; kmax = F(c.kmax); klo = c.klo
    assert klo < kmax and c.ym < cap(klo)
    w = []
    s = sup_family_y(c, T, kmax, c.ym, cap(kmax)); w.append(s)        # F1
    if s is None: return None
    s = sup_family_y(c, T, klo, c.ym, cap(klo)); w.append(s)          # F2
    if s is None: return None
    ka = max(klo, c.R['cap_inv'](c.ym))
    s = sup_family_F3(c, T, ka, kmax); w.append(s)                    # F3
    if s is None: return None
    # w >= 0 on the families (used by the M -> M0 step): (cap(kmax) - q) * (1/T)/k <= 1 at k = kmax and klo
    return (True, w) if detail else True

# ---------------------------------------------------------------- Case 2 (C2J), generic q (q = 0 for X6C)
def poly_lower_nonneg(p, ua, ub, maxbox=3000):
    """True if p(u) >= 0 certified on [ua, ub]; False if a certified negative point found; None otherwise"""
    stack = [(F(ua), F(ub))]; nb = 0
    while stack:
        u, v = stack.pop(); nb += 1
        if nb > maxbox: return None
        bx = p.box(u, v)
        if bx.lo >= 0: continue
        mval = p.at((u + v) / 2)
        if mval.hi < 0: return False
        if v - u < F(1, 10 ** 12): return None
        m = (u + v) / 2; stack += [(u, m), (m, v)]
    return True

def G_poly(c, delta, Y, Z, U, b):
    s = c.sqM
    return P([-(U / 2) * Y, delta * s, -b, -delta * Z / (2 * s), I(0), delta / (2 * s)])

def case2(c, T, lam, q, kmax, ym, ymax, due, npieces=16, want_fail=False):
    """C2J at M0. Returns True (certified pass), False (certified failure of some sub-condition), None."""
    T = F(T); lam = F(lam); dmin, uu, e = due
    delta = lam + (1 - lam) * dmin; rho = lam / delta
    E = lam * (1 + q) + (1 - lam) * (e + 1); U = lam + (1 - lam) * uu; b = E - U / 2
    A = c.Ab; M = c.M; tau = c.tau; m0 = c.m0
    def Yb(y): return A * (T * kmax + q - y)
    def Zb(y): return Yb(y) + 2 * rho * y
    res = True
    for j in range(npieces):
        ya = ym + (ymax - ym) * F(j, npieces); yb = ym + (ymax - ym) * F(j + 1, npieces)
        act = LT(m0, Yb(ya))          # piece active iff Ybar(ya) > m0
        if act is False: continue
        sub = []
        Zm = vmax(Zb(ya), Zb(yb))
        sub.append(LT(Psi(Zm, tau) / (2 * M), 1))                                   # (i)
        yh = vmin(tau, Yb(ya))
        lhs = delta * root(M / yh, 2) * (1 - rho * yh * yb / M)
        sub.append(LE(E, lhs))                                                       # (ii)
        top = vmin(tau, Yb(ya) / 2)
        cond3 = LE(m0, top)
        ua = root(m0, 2).lo; ub = root(top, 2).hi
        if cond3 is not False and ua <= ub:                                          # (iii)
            for y in (ya, yb):
                r = poly_lower_nonneg(G_poly(c, delta, Yb(y), Zb(y), U, b), ua, ub)
                if r is True: continue
                sub.append(False if (r is False and cond3 is True) else None)
        cond4 = LE(tau, Yb(ya) / 2)
        if cond4 is not False:                                                       # (iv)
            for y in (ya, yb):
                th = Psi(Zb(y), tau) / (2 * M)
                Gt = delta * (1 - th) * root(M * tau, 2) - (U / 2) * Yb(y) - b * tau
                r = LE(0, Gt)
                if r is True: continue
                sub.append(False if (r is False and cond4 is True) else None)
        r = AND(*sub)
        if r is False and act is True: return False
        if r is not True: res = None
    return res

def case2_row(c, T, lam):
    R = c.R; kmax = F(c.kmax)
    ymax = min(R['cap'](kmax), F(T) * kmax + c.q)
    return case2(c, T, lam, c.q, kmax, c.ym, ymax, R['due'])

# ---------------------------------------------------------------- X6C
def x6c_case1(c, T):
    T = F(T); n = c.n; M = c.M; A = c.Ab; tau = I(c.tau)
    side = AND(LE(2 * n, tau.sq()), LE(c.m0, tau))
    parts = [side]
    for t in (tau, c.m0):
        v1 = n * (A.sq() / t.sq() + A.sq() * t / M)
        w = 1 - A / t - A * t.sq() / M
        w = V(max(w.lo, 0), max(w.hi, 0), exact=True)
        parts.append(LT(v1 + w / T, 1))                                              # (A)
    M1 = F(n * n); M113 = root(M1, 3)
    term = 3 * M1 / (2 * n * (M113 - 1).sq()) / (1 - c.omp)
    parts.append(LT((1 + term + A * M1 / (2 * n * n)) / T, 1))                       # (B)
    return AND(*parts)

def x6c_case2(c, T):
    T = F(T); n = c.n; M = c.M; tau = c.tau; A = c.Ab; m0 = c.m0
    Yh = T * n * A
    th = Psi(Yh, tau) / (2 * M)
    parts = [LT(th, 1)]
    top = vmin(tau, Yh / 2)
    ua = root(m0, 2).lo; ub = root(top, 2).hi
    g = G_poly(c, I(1), Yh, Yh, I(1), I(F(1, 2)))
    if ua <= ub:
        r = poly_lower_nonneg(g, ua, ub)
        c3 = LE(m0, top)
        parts.append(r if (r is not False or c3 is True) else None)
    c4 = LE(tau, Yh / 2)
    if c4 is not False:
        Gt = root(M * tau, 2) * (1 - th) - Yh / 2 - F(tau) / 2
        r = LE(0, Gt)
        parts.append(r if c4 is True else (True if r is True else None))
    return AND(*parts)

def x6c(c, T): return AND(x6c_case1(c, T), x6c_case2(c, T))
