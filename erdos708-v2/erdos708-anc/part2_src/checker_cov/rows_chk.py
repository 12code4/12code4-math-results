# Checker's own evaluation of the rows D1L, D2cL, D2nL (S30, band070 note §3) and D3Y (S40, lower060 note §3) at a
# given (n, M0), written from the notes' statements only (not from d3l_A/d3l_B/d3y/worklist code).
#
# Arithmetic: exact Fractions.  Irrational quantities are replaced by rational bounds in the direction that keeps the
# lemma valid (see the checker note §2):
#   * A_bar := any rational >= 1 + eta(M0) (the lemmas only use Y < A_bar*Lambda, A_bar >= 1, A_bar <= 2);
#   * m0 := any rational <= M0^(1/3) (the chord through [m0, tau] is valid for any left end <= M^(1/3));
#   * D1L: y_m = k_lo := rational <= sqrt(M0) (lower bounds of y_V and k);
#   * sqrt(M0) in G: lower bound in the positive terms, upper bound in u^5/(2 sqrt M);  u-ranges widened outward.
# Sups over x in [0, 1/T]: exact (quadratic).  D3Y's tau-branch: bisection in y (F1, F2) or k (F3) with exact
# coefficient upper bounds.  C2J(iii): exact root counting (sympy, Sturm) of a rational lower-bound polynomial.
import sys, math
from fractions import Fraction as F
from math import isqrt

SC = 10 ** 24


def sqrt_lo(q):
    q = F(q)
    return F(isqrt(q.numerator * SC * SC // q.denominator), SC)


def sqrt_hi(q):
    q = F(q)
    v = F(isqrt(-((-q.numerator * SC * SC) // q.denominator)) + 1, SC)
    assert v * v >= q
    return v


def icbrt(N):
    """floor of the real cube root of the integer N >= 0 (integer Newton)"""
    if N < 2:
        return N
    x = 1 << ((N.bit_length() + 2) // 3)          # x >= cbrt(N)
    while True:
        y = (2 * x + N // (x * x)) // 3
        if y >= x:
            break
        x = y
    while x ** 3 > N: x -= 1
    while (x + 1) ** 3 <= N: x += 1
    return x


def cbrt_lo(q):
    q = F(q)
    v = F(icbrt(q.numerator * SC ** 3 // q.denominator), SC)
    assert v ** 3 <= q
    return v


# ----------------------------------------------------------------------------------------------------------------
# Row parameters (band070 note §3.1 table; lower060 note §3 for D3Y)
ROWS = {
    #          q  kmax_off  ym          klo          c_q       c_V      kappa  cap(kmax) mult, add     (dmin, u, e)
    'D1L':  dict(q=1, koff=1, cq=F(0), cV=F(0), kap=0, capm=F(1), capa=0, dmin=F(1, 2), uu=2, ee=1),
    'D2cL': dict(q=1, koff=3, cq=F(0), cV=F(0), kap=0, capm=F(1), capa=0, dmin=F(1, 2), uu=2, ee=1),
    'D2nL': dict(q=2, koff=3, cq=F(2, 5), cV=F(1, 2), kap=2, capm=F(5, 4), capa=2, dmin=F(1, 3), uu=4, ee=3),
    'D3Y':  dict(q=3, koff=1, cq=None, cV=F(10, 11), kap=6, capm=F(31, 22), capa=6, dmin=F(4, 15), uu=8, ee=7),
}


class Setup:
    """All M0-dependent quantities of a row at (n, M0), exact rationals with the bound directions above."""

    def __init__(self, row, n, M0):
        P = ROWS[row]
        self.row, self.n, self.M = row, n, F(M0)
        M = self.M
        self.q = P['q']
        self.kmax = F(n + P['koff'])
        self.tau = M / (2 * n)
        self.yo = M / (2 * n - 1)
        self.sM_lo, self.sM_hi = sqrt_lo(M), sqrt_hi(M)
        self.m0 = cbrt_lo(M)                                   # <= M0^(1/3)
        # eta = min(1/sigma, X/(1-X)), sigma = sqrt(M/kmax), X = M^(-1/3); upper bound
        e1 = sqrt_hi(self.kmax / M)
        Xhi = 1 / self.m0
        e2 = Xhi / (1 - Xhi)
        self.Abar = 1 + min(e1, e2)
        if row == 'D1L':
            self.ym = self.sM_lo
            self.klo = self.sM_lo
        elif row == 'D2cL':
            self.ym = 2 * self.yo
            self.klo = 2 * self.yo
        elif row == 'D2nL':
            self.ym = 2 * self.yo
            self.klo = 2 * self.yo - 2
        elif row == 'D3Y':
            self.ym = 3 * self.yo
            self.klo = F(8, 3) * self.yo - 6
        self.cq, self.cV, self.kap = P['cq'], P['cV'], P['kap']
        self.capm, self.capa = P['capm'], P['capa']
        self.dmin, self.uu, self.ee = P['dmin'], P['uu'], P['ee']

    def tofloat(self):
        import copy
        f = copy.copy(self)
        for k, v in list(vars(self).items()):
            if isinstance(v, F):
                setattr(f, k, float(v))
        f.exact = False
        return f

    exact = True

    def cap(self, k):
        return self.capm * (k + self.capa)

    def side(self):
        """(S) m0 <= d, A_bar <= 2, plus the row's own hypotheses on M (band070 §3.1 'needs', without Hall)."""
        n, M = self.n, self.M
        d = self.ym - self.q
        ok = self.m0 <= d and self.Abar <= 2
        if self.row == 'D1L':
            ok = ok and 9 * M <= 16 * n * n                  # M <= 16 n^2 / 9
        if self.row == 'D2nL':
            ok = ok and 15 * M >= 8 * n * n                   # M >= (8/15) n^2
        return ok


def qsup(a0, a1, a2, X):
    """exact sup over x in [0, X] of a0 + a1 x + a2 x^2"""
    v = max(a0, a0 + a1 * X + a2 * X * X)
    if a2 < 0:
        xs = -a1 / (2 * a2)
        if 0 < xs < X:
            v = max(v, a0 + a1 * xs + a2 * xs * xs)
    return v


def coef(S, t, y, d, k, vq):
    """coefficients of k*Phi_t(x/k) (lower060 §3.1 / band070 §3.2), with y_m -> y, d = y - q, extra x^2 V-term vq*x^2:
       a0 = k(A^2/t^2 + A^2 t/M);  a1 = 1 - 2dA^2/t^2 + (2q-1)A/t + A t(2y - t - 2dA)/M;
       a2 = [A^2 d^2/t^2 - (2q-1)A d/t + q(q-1) + A d t(A d - 2y + t)/M]/k + vq"""
    A, M, q = S.Abar, S.M, S.q
    a0 = k * (A * A / (t * t) + A * A * t / M)
    a1 = 1 - 2 * d * A * A / (t * t) + (2 * q - 1) * A / t + A * t * (2 * y - t - 2 * d * A) / M
    a2 = (A * A * d * d / (t * t) - (2 * q - 1) * A * d / t + q * (q - 1) + A * d * t * (A * d - 2 * y + t) / M) / k + vq
    return a0, a1, a2


def c1q_branch_vals(S, T):
    """the C1Q terms max over t in {tau, m0}, k in {klo, kmax}; for D3Y only the m0 branch (tau handled by C1Y)"""
    X = 1 / F(T)
    y, d = S.ym, S.ym - S.q
    out = []
    for k in (S.klo, S.kmax):
        if S.row != 'D3Y':
            # tau-branch: V_tau = c_q y_m xi^2  -> k*V = c_q y_m x^2 / k
            a = coef(S, S.tau, y, d, k, S.cq * y / k)
            out.append(('tau', k, qsup(*a, X)))
        # m0-branch: V_m0 = c_V (k + kappa) xi^2 -> k*V = c_V (k + kappa) x^2 / k
        a = coef(S, S.m0, y, d, k, S.cV * (k + S.kap) / k)
        out.append(('m0', k, qsup(*a, X)))
    return out


# ---------------- D3Y tau-branch (C1Y-sigma), families F1, F2, F3 ----------------
RSTEPS = [(F(29, 8), F(11, 25)), (F(19, 4), F(16, 29)), (F(31, 6), F(12, 19)), (None, F(20, 31))]


def Rhat(s):
    """R-hat(s) of Lemma VVsigma, s = y/y_o: 11/25 for s < 29/8, 16/29 for s < 19/4, 12/19 for s < 31/6, else 20/31"""
    for lim, val in RSTEPS:
        if lim is None or s < lim:
            return val


def quad_max(c0, c1, c2, lo, hi):
    v = max(c0 + c1 * lo + c2 * lo * lo, c0 + c1 * hi + c2 * hi * hi)
    if c2 < 0:
        ys = -c1 / (2 * c2)
        if lo < ys < hi:
            v = max(v, c0 + c1 * ys + c2 * ys * ys)
    return v


def tau_coefs_y(S, R):
    """D3Y tau-branch with d = y - 3: a1 = al0 + al1*y ; k*a2 = Q(y) = b0 + b1 y + b2 y^2 (R = R-hat constant)"""
    A, M, t = S.Abar, S.M, S.tau
    # a1 = 1 - 2(y-3)A^2/t^2 + 5A/t + A t (2y - t - 2(y-3)A)/M
    al0 = 1 + 6 * A * A / (t * t) + 5 * A / t + A * t * (-t + 6 * A) / M
    al1 = -2 * A * A / (t * t) + A * t * (2 - 2 * A) / M
    # Q = A^2 (y-3)^2/t^2 - 5A(y-3)/t + 6 + A (y-3) t (A(y-3) - 2y + t)/M + R y
    # expand with c = y-3: A^2 c^2/t^2 - 5Ac/t + 6 + (A t/M)(A c^2 - 2 y c + t c) + R y ; y = c + 3
    #   -2yc = -2c^2 - 6c
    # in c: c^2 [A^2/t^2 + (At/M)(A - 2)] + c [-5A/t + (At/M)(-6 + t)] + 6 + R(c + 3)
    g2 = A * A / (t * t) + (A * t / M) * (A - 2)
    g1 = -5 * A / t + (A * t / M) * (t - 6) + R
    g0 = 6 + 3 * R
    # convert c = y - 3: g2 (y-3)^2 + g1 (y-3) + g0
    b2 = g2
    b1 = g1 - 6 * g2
    b0 = 9 * g2 - 3 * g1 + g0
    return al0, al1, (b0, b1, b2)


def d3y_tau_box(S, X, k_lo, k_hi, y_lo, y_hi):
    """upper bound of sup kPhi_tau(x/k; y) over x in [0,X], k in [k_lo,k_hi], y in [y_lo,y_hi] (all > 0)"""
    R = Rhat(y_hi / S.yo)                       # R-hat nondecreasing: value at the upper end
    al0, al1, (b0, b1, b2) = tau_coefs_y(S, R)
    A, M, t = S.Abar, S.M, S.tau
    Phi0 = A * A / (t * t) + A * A * t / M
    a0 = k_hi * Phi0
    a1 = max(al0 + al1 * y_lo, al0 + al1 * y_hi)
    Qh = quad_max(b0, b1, b2, y_lo, y_hi)
    a2 = Qh / k_lo if Qh >= 0 else Qh / k_hi
    return qsup(a0, a1, a2, X)


def d3y_tau(S, T, maxdepth=60):
    """(tau) of C1Y-sigma: sup over F1, F2, F3 < 1 ?  returns (ok, worst bound found)"""
    X = 1 / F(T)
    yo = S.yo
    stepys = [lim * yo for lim, _ in RSTEPS if lim is not None]
    worst = F(0)

    def split_y(lo, hi):
        pts = [lo] + [s for s in stepys if lo < s < hi] + [hi]
        return list(zip(pts[:-1], pts[1:]))

    def run(boxes, mk):
        nonlocal worst
        stack = [(b, 0) for b in boxes]
        while stack:
            (lo, hi), dep = stack.pop()
            v = mk(lo, hi)
            if v < 1:
                continue
            if dep >= maxdepth:
                worst = max(worst, v)
                return False
            mid = (lo + hi) / 2
            stack.append(((lo, mid), dep + 1)); stack.append(((mid, hi), dep + 1))
        return True

    ym = S.ym
    # F1: k = kmax, y in [ym, cap(kmax)]
    if ym <= S.cap(S.kmax):
        if not run(split_y(ym, S.cap(S.kmax)), lambda lo, hi: d3y_tau_box(S, X, S.kmax, S.kmax, lo, hi)):
            return False, ('F1', worst)
    # F2: k = klo, y in [ym, cap(klo)]
    if ym <= S.cap(S.klo):
        if not run(split_y(ym, S.cap(S.klo)), lambda lo, hi: d3y_tau_box(S, X, S.klo, S.klo, lo, hi)):
            return False, ('F2', worst)
    # F3: y = cap(k), k in [klo, kmax], y >= ym  <=> k >= (22/31) ym - 6
    k1 = max(S.klo, ym / S.capm - S.capa)
    if k1 <= S.kmax:
        kpts = [k1] + [s / S.capm - S.capa for s in stepys if k1 < s / S.capm - S.capa < S.kmax] + [S.kmax]
        boxes = list(zip(kpts[:-1], kpts[1:]))
        if not run(boxes, lambda lo, hi: d3y_tau_box(S, X, lo, hi, S.cap(lo), S.cap(hi))):
            return False, ('F3', worst)
    return True, None


# ---------------- Case 2: Lemma C2J ----------------
def Psi(Z, tau):
    return tau * (Z - tau) if Z >= 2 * tau else Z * Z / 4


def nonneg_poly_on(coeffs, a, b):
    """exact: polynomial sum coeffs[i] u^i >= 0 on [a, b]?  (Sturm root count; a touching root counts as failure)"""
    import sympy
    u = sympy.Symbol('u')
    p = sympy.Poly(sum(sympy.Rational(c.numerator, c.denominator) * u ** i for i, c in enumerate(coeffs)), u)
    va = sum(c * a ** i for i, c in enumerate(coeffs))
    if va <= 0:
        return False
    return p.count_roots(sympy.Rational(a.numerator, a.denominator), sympy.Rational(b.numerator, b.denominator)) == 0


def c2j(S, T, lam, P=16):
    """(C2J) at M0 for every piece; returns (ok, reason).  On a float Setup (S.exact False): same formulas in floats,
    (iii) by sampling, used only as a prefilter."""
    if S.exact:
        T, lam = F(T), F(lam)
        slo, shi = sqrt_lo, sqrt_hi
    else:
        T, lam = float(T), float(lam)
        slo = shi = lambda z: math.sqrt(z)
    q, M, tau, A = S.q, S.M, S.tau, S.Abar
    dl = lam + (1 - lam) * S.dmin
    rho = lam / dl
    E = lam * (1 + q) + (1 - lam) * (S.ee + 1)
    U = lam + (1 - lam) * S.uu
    b = E - U / 2
    kmax = S.kmax
    Ybar = lambda y: A * (T * kmax + q - y)
    Zbar = lambda y: Ybar(y) + 2 * rho * y
    ymax = min(S.cap(kmax), T * kmax + q)
    if S.ym >= ymax:
        return True, 'empty y-range'
    m0 = S.m0
    sl, sh = S.sM_lo, S.sM_hi
    for j in range(P):
        ya = S.ym + (ymax - S.ym) * j / P
        yb = S.ym + (ymax - S.ym) * (j + 1) / P
        if not Ybar(ya) > m0:
            continue
        # (i)
        if not Psi(max(Zbar(ya), Zbar(yb)), tau) / (2 * M) < 1:
            return False, ('i', j)
        # (ii)  dl sqrt(M/yh) (1 - rho yh yb / M) >= E,  yh = min(tau, Ybar(ya))
        yh = min(tau, Ybar(ya))
        fac = 1 - rho * yh * yb / M
        if fac <= 0 or not dl * slo(M / yh) * fac >= E:
            return False, ('ii', j)
        # (iii)
        top = min(tau, Ybar(ya) / 2)
        if top >= m0:
            ulo, uhi = slo(m0), shi(top)
            for y in (ya, yb):
                Y, Z = Ybar(y), Zbar(y)
                # G >= dl[sl u - Z u^3/(2 sl) + u^5/(2 sh)] - (U/2) Y - b u^2   (u > 0, Z > 0)
                co = [-(U / 2) * Y, dl * sl, -b, -dl * Z / (2 * sl), 0 * b, dl / (2 * sh)]
                if S.exact:
                    good = nonneg_poly_on(co, ulo, uhi)
                else:
                    good = all(sum(c * uu ** i for i, c in enumerate(co)) >= 0
                               for uu in [ulo + (uhi - ulo) * i / 400 for i in range(401)])
                if not good:
                    return False, ('iii', j, y == yb)
        # (iv)
        if tau <= Ybar(ya) / 2:
            sMt = slo(M * tau)
            for y in (ya, yb):
                fac = 1 - Psi(Zbar(y), tau) / (2 * M)
                lhs = dl * fac * (sMt if fac >= 0 else shi(M * tau)) - (U / 2) * Ybar(y) - b * tau
                if not lhs >= 0:
                    return False, ('iv', j, y == yb)
    return True, None


def case1(S, T):
    """(C1Q) [and (C1Y-sigma) for D3Y] at (n, M0) and T"""
    if not S.side():
        return False, 'side'
    for br, k, v in c1q_branch_vals(S, T):
        if not v < 1:
            return False, ('c1q', br, float(k), float(v))
    if S.row == 'D3Y':
        ok, why = d3y_tau(S, T)
        if not ok:
            return False, ('c1y', why[0], float(why[1]))
    return True, None


def row_pass(row, n, M0, T, lam):
    S = Setup(row, n, M0)
    ok, why = case1(S, T)
    if not ok:
        return False, why
    return c2j(S, T, lam)


# ---------------- Hall-type closed forms (as stated in the notes) ----------------
HALL = {
    'S1': lambda n, M: M * M >= 2 * n * (2 * n - 1) ** 2,                      # Prop S1 (gsdemand note)
    'Ch': lambda n, M: M ** 3 >= 8 * n ** 3 * (2 * n - 1) ** 2,                # Prop Ch
    'HSL': lambda n, M: M ** 3 >= 2 * n * (2 * n - 1) ** 4 and M * M >= 8 * n * (2 * n - 1) ** 2,  # Lemma HSL
    'K4': lambda n, M: 71 * M >= 20 * (2 * n - 1) * (n + 15),                  # Lemma K4 (band070 §1)
    'K5': lambda n, M: 21 * M >= 5 * (2 * n - 1) * (n + 31),                   # K5 guard (pilot060 §2)
    'split': lambda n, M: 2 * M >= n * (n + 3),                                # Lemma D3 => D <= 1 (band070 §1)
}


# ---------------- Row X6C (lower060 note §4): V = {}, k <= n ----------------
def x6c_pass(n, M0, T):
    """(X6C) at (n, M0) for one T; exact, with the same bound directions as above.  Returns (ok, reason)."""
    n, M, T = n, F(M0), F(T)
    tau = M / (2 * n)
    m0 = cbrt_lo(M)                                   # <= M0^(1/3)
    sig_inv_hi = sqrt_hi(F(n) / M)                    # 1/sigma, sigma = sqrt(M/n)
    Xhi = 1 / m0
    A = 1 + min(sig_inv_hi, Xhi / (1 - Xhi))          # >= 1 + eta(M0)
    if not (tau * tau >= 2 * n and m0 <= tau and A <= 2 and m0 <= n * A * T):
        return False, 'side'
    # (A)
    for t in (tau, m0):
        v = n * (A * A / (t * t) + A * A * t / M) + max(F(0), 1 - A / t - A * t * t / M) / T
        if not v < 1:
            return False, ('A', float(v))
    # (B): omega' = min(((1+1/sigma)/M)^(1/3), 1/(M^(1/3)-1)), upper bound
    om = min(cbrt_hi((1 + sig_inv_hi) / M), 1 / (m0 - 1))
    M1 = F(n * n)
    c1 = cbrt_lo(M1)
    vB = (1 + 3 * M1 / (2 * n * (c1 - 1) ** 2) / (1 - om) + A * M1 / (2 * n * n)) / T
    if not vB < 1:
        return False, ('B', float(vB))
    # (C2): q = 0, lambda = 1, Z = Y, Yhat = T n A
    Yh = T * n * A
    theta = Psi(Yh, tau) / (2 * M)
    if not theta < 1:
        return False, 'theta'
    top = min(tau, Yh / 2)
    sl, sh = sqrt_lo(M), sqrt_hi(M)
    if top >= m0:
        # G(u) >= sl u - Yh u^3/(2 sl) + u^5/(2 sh) - Yh/2 - u^2/2
        co = [-Yh / 2, sl, F(-1, 2), -Yh / (2 * sl), F(0), 1 / (2 * sh)]
        if not nonneg_poly_on(co, sqrt_lo(m0), sqrt_hi(top)):
            return False, 'G'
    if tau <= Yh / 2:
        if not sqrt_lo(M * tau) * (1 - theta) - Yh / 2 - tau / 2 >= 0:
            return False, 'Gtilde'
    return True, None


def cbrt_hi(q):
    q = F(q)
    v = F(icbrt(-((-q.numerator * SC ** 3) // q.denominator)) + 1, SC)
    assert v ** 3 >= q
    return v


X6GRID = [F(110 + i, 100) for i in range(341)]


def x6c_find(n, M0, hint=None):
    order = list(X6GRID)
    if hint is not None and hint in order:
        order.remove(hint); order.insert(0, hint)
    for T in order:
        ok, why = x6c_pass(n, M0, T)
        if ok:
            return T, None
    return None, why


# ---------------- Prop XV7 (xv6-lower note §4-§6): V = {v}, v^2 > M, k <= n ----------------
def xv7_pass(n, M0, T, lam):
    """(C1C) and (C2P) at (n, M0), one (T, lambda).  Exact, bound directions as above; in (C2P) the statement's
    (iii)-(iv) (concavity form) is replaced by what its step 5 needs: G >= 0 on [u_lo, u_hi] (root count)."""
    M, T, lam = F(M0), F(T), F(lam)
    tau = M / (2 * n)
    m0 = cbrt_lo(M)
    sig_inv_hi = sqrt_hi(F(n) / M)
    Xhi = 1 / m0
    A = 1 + min(sig_inv_hi, Xhi / (1 - Xhi))
    om = min(cbrt_hi((1 + sig_inv_hi) / M), 1 / (m0 - 1))
    ym = M / (2 * n - 1)
    d = ym - 1
    # (S), (Zc)
    if not (m0 <= d and A <= 2 and (T - 1) * (1 - om) >= 1):
        return False, 'S/Zc'
    # (C1C): t in {tau, m0}, k in {ym, n}
    for t in (tau, m0):
        for k in (ym, F(n)):
            a0 = k * (A * A / (t * t) + A * A * t / M)
            a1 = 1 - 2 * d * A * A / (t * t) + A / t + A * t * (2 * ym - t - 2 * d * A) / M
            a2 = (A * A * d * d / (t * t) - A * d / t + A * d * t * (A * d - 2 * ym + t) / M) / k
            v = qsup(a0, a1, a2, 1 / T)
            if not v < 1:
                return False, ('C1C', float(v))
    # (C2P)
    Lmin = ym - 1
    if Lmin >= n - 1:
        return True, 'Lmin'
    dl = (1 + lam) / 2
    rho = lam / dl
    U, E, b = 2 - lam, F(2), 1 + lam / 2
    Yh = (T * n - Lmin) * A
    Zh = max((T * n - L) * A + 2 * rho * (L + 1) for L in (Lmin, F(n - 1)))
    theta = Psi(Zh, tau) / (2 * M)
    if not theta < 1:
        return False, 'theta'
    kap = dl * (1 - theta)
    sl, sh = sqrt_lo(M), sqrt_hi(M)
    if not 2 * sqrt_hi(min(tau, Yh)) <= kap * sl:
        return False, 'ii'
    ulo = sqrt_lo(m0)                               # <= M^(1/6)
    top = min(tau, Yh / 2)
    if ulo * ulo <= top:
        co = [-(U / 2) * Yh, dl * sl, -b, -dl * Zh / (2 * sl), F(0), dl / (2 * sh)]
        if not nonneg_poly_on(co, ulo, sqrt_hi(top)):
            return False, 'G'
    if tau <= Yh / 2:
        # G~(sqrt tau) = kap sqrt(M tau) - (U/2) Yh - b tau
        if not kap * sqrt_lo(M * tau) - (U / 2) * Yh - b * tau >= 0:
            return False, 'Gtilde'
    return True, None


XVGRID = [F(110 + i, 100) for i in range(341)]
XVL = [F(i, 4) for i in range(5)]


def xv7_find(n, M0):
    last = None
    for T in XVGRID:
        for lam in reversed(XVL):
            ok, why = xv7_pass(n, M0, T, lam)
            if ok:
                return (T, lam), None
            last = why
            if why in ('S/Zc',) or (isinstance(why, tuple) and why[0] == 'C1C'):
                break                                  # Case 1 does not depend on lambda
    return None, last


TGRID = [F(150 + i, 100) for i in range(301)]
LGRID = [F(i, 8) for i in range(9)]


def find_pass(row, n, M0, tgrid=TGRID, lgrid=LGRID, hint=None):
    """search (T, lambda): first float prefilter by the same formulas in floats is not used; we order T by a cheap
    exact test of Case 1 (monotone in T: larger T -> smaller x-range) and try Case 2 upward from the least T that
    passes Case 1.  Returns ((T, lam), None) or (None, info)."""
    S = Setup(row, n, M0)
    if not S.side():
        return None, 'side'
    # least T in the grid passing Case 1 (Case 1 is monotone in T: the sup is over x in [0, 1/T])
    lo, hi = 0, len(tgrid) - 1
    if not case1(S, tgrid[hi])[0]:
        return None, 'case1 fails at T=%s' % tgrid[hi]
    while lo < hi:
        mid = (lo + hi) // 2
        if case1(S, tgrid[mid])[0]:
            hi = mid
        else:
            lo = mid + 1
    i1 = lo
    order = list(range(i1, len(tgrid)))
    if hint is not None and hint in tgrid and tgrid.index(hint) >= i1:
        order.remove(tgrid.index(hint)); order.insert(0, tgrid.index(hint))
    last = None
    Sf = S.tofloat()
    for i in order:
        for lam in sorted(lgrid, reverse=True):
            okf, whyf = c2j(Sf, tgrid[i], lam)          # float prefilter (proposes only)
            if not okf:
                last = (str(tgrid[i]), str(lam), 'float', whyf)
                continue
            ok, why = c2j(S, tgrid[i], lam)              # exact certification
            if ok:
                # Case 1 at this very T (not only through the monotonicity in T used by the search)
                assert case1(S, tgrid[i])[0], ('case1 not monotone in T?', row, n, M0, tgrid[i])
                return (tgrid[i], lam), None
            last = (str(tgrid[i]), str(lam), 'exact', why)
    return None, ('case2 fails for every T >= %s' % tgrid[i1], last)


if __name__ == '__main__':
    row, n, M0 = sys.argv[1], int(sys.argv[2]), int(sys.argv[3])
    print(row, n, M0, find_pass(row, n, M0))
