# Referee 2 (lower060 note, sections 3-4): a third checker for rows D3Y and X6C, written from the note's statements
# (C1Y-sigma, C2J with the VV3 cap, (X6C) (A)/(B)/(C2)), not from d3y.py / x6c.py / d3l_A.py / d3l_B.py.
#
# Method: exact rational arithmetic only (Fractions + sympy polynomials over QQ).  Irrational inputs (sqrt M, M^(1/3),
# A = 1 + eta(M0), omega', sqrt(M tau)) are replaced by rational bounds verified by exact squaring / cubing, and each
# condition is replaced by a rational sufficient condition using the monotonicity noted at each step.  Suprema over
# (x, y) or (x, k) are proved exactly: for a quadratic A(t) + B(t) x + C(t) x^2 in x on [0, X] with polynomial
# coefficients in t, "< 0 for all (x, t)" follows from  A < 0,  A + B X + C X^2 < 0  (no real root on the t-interval,
# sympy count_roots) and, at every t, one of  C > 0, B < 0, B + 2 C X > 0, B^2 - 4 A C < 0  (bisection in t until one
# holds uniformly on each sub-interval).  G >= 0 on a u-interval: a rational lower polynomial with no root there.
#
# Only the PASS direction is certified (a pass here implies the note's condition holds at that (n, T, lam)).
# usage: ref2_exact.py d3y c n_lo n_hi T lam | x6c c n_lo n_hi T
import sys, time
from fractions import Fraction as Fr
import sympy as sp
import mpmath
mpmath.mp.dps = 90
DEN = 10 ** 40

def iroot(N, k):
    """floor(N^(1/k)) for a nonnegative integer N."""
    if N == 0: return 0
    x = int(mpmath.floor(mpmath.root(mpmath.mpf(N), k)))
    while x ** k > N: x -= 1
    while (x + 1) ** k <= N: x += 1
    return x
def root_bounds(q, k):
    """rationals lo <= q^(1/k) <= hi (q > 0), width 1/DEN, verified exactly."""
    q = Fr(q); N = (q.numerator * DEN ** k) // q.denominator
    s = iroot(N, k); lo, hi = Fr(s, DEN), Fr(s + 1, DEN)
    assert lo ** k <= q <= hi ** k
    return lo, hi
R = lambda f: sp.Rational(f.numerator, f.denominator)
t_, x_ = sp.symbols('t x')

def neg_on(P, t1, t2):
    """P(t) < 0 for all t in [t1, t2] (P a sympy expression in t_ with rational coefficients)."""
    P = sp.Poly(sp.expand(P), t_, domain='QQ')
    if P.is_zero: return False
    if P.eval(R(t1)) >= 0: return False
    if P.degree() <= 0: return True
    return P.count_roots(R(t1), R(t2)) == 0
def pos_on(P, t1, t2): return neg_on(-P, t1, t2)

def quad_neg(A, B, C, t1, t2, X, depth=0):
    """A(t) + B(t) x + C(t) x^2 < 0 for all x in [0, X], t in [t1, t2]."""
    if depth == 0:
        if not neg_on(A, t1, t2): return False, 'f(0)'
        if not neg_on(A + B * X + C * X * X, t1, t2): return False, 'f(X)'
    for cond in (C, -B, B + 2 * C * X, -(B * B - 4 * A * C)):
        if pos_on(cond, t1, t2): return True, depth
    if depth > 24: return False, ('vertex', float(t1), float(t2))
    m = (t1 + t2) / 2
    ok1 = quad_neg(A, B, C, t1, m, X, depth + 1)
    if not ok1[0]: return ok1
    return quad_neg(A, B, C, m, t2, X, depth + 1)

def quad_sup1(a, b, c, X):
    """exact sup over [0, X] of a + b x + c x^2 (Fractions)."""
    v = max(a, a + b * X + c * X * X)
    if c < 0 and 0 < -b / (2 * c) < X: v = max(v, a - b * b / (4 * c))
    return v

def Psi(Z, tau): return Z * Z / 4 - max(Fr(0), Z / 2 - tau) ** 2

def poly_pos_on_u(Gu, u1, u2):
    """Gu(u) > 0 on [u1, u2] (sympy expression in t_)."""
    return pos_on(Gu, u1, u2)

# ------------------------------------------------------------------ common bounds
def common(c, n, kmax):
    M = Fr(c) * n * n
    sM_lo, sM_hi = root_bounds(M, 2)
    m0_lo, m0_hi = root_bounds(M, 3)
    sig_lo, sig_hi = root_bounds(M / kmax, 2)
    # A = 1 + min(1/sigma, X/(1-X)), X = 1/m0;  X/(1-X) = 1/(m0 - 1)
    A_hi = 1 + min(1 / sig_lo, 1 / (m0_lo - 1))
    A_lo = 1 + min(1 / sig_hi, 1 / (m0_hi - 1))
    return dict(M=M, sM_lo=sM_lo, sM_hi=sM_hi, m0_lo=m0_lo, m0_hi=m0_hi, sig_lo=sig_lo, sig_hi=sig_hi, A_lo=A_lo, A_hi=A_hi)

# ------------------------------------------------------------------ D3Y
STEPS = [(Fr(29, 8), Fr(11, 25)), (Fr(19, 4), Fr(16, 29)), (Fr(31, 6), Fr(12, 19))]
RLAST = Fr(20, 31)
def Rh_pieces(y1, y2, yo):
    """split [y1, y2] into closed sub-intervals on whose interior Rh(y/yo) is constant; value = Rh on the half-open
    piece [a, b) (sup over the closed piece of a continuous bound >= sup over the half-open one)."""
    cuts = [s * yo for s, _ in STEPS if y1 < s * yo < y2]
    pts = [y1] + cuts + [y2]; out = []
    for a, b in zip(pts, pts[1:]):
        s = a / yo; r = RLAST
        for lim, rv in STEPS:
            if s < lim: r = rv; break
        out.append((a, b, r))
    return out

def d3y_check(c, n, T, lam, verbose=False):
    kmax = Fr(n + 1); P = common(c, n, kmax); M = P['M']
    A_hi, A_lo = P['A_hi'], P['A_lo']
    tau = M / (2 * n); yo = M / (2 * n - 1); ym = 3 * yo; d = ym - 3
    klo = max(Fr(8, 3) * yo - 6, yo)
    cap = lambda k: Fr(31, 22) * (k + 6)
    X = 1 / Fr(T)
    if klo >= kmax: return True, 'vacuous: k_lo >= k_max (no k with k_lo < k <= k_max)'   # only for c near 1
    # (S)
    if not (P['m0_hi'] <= d and A_hi <= 2): return False, 'S'
    # ---- m0-branch: k in {klo, kmax}; w = 1 - d xi >= 0 on xi <= X/k; Phi_m0 bounded above termwise
    m0l, m0h = P['m0_lo'], P['m0_hi']; cV = Fr(10, 11); kap = 6
    for k in (klo, kmax):
        assert 1 - d * X / k > 0
        xi = sp.Symbol('xi'); w = 1 - R(d) * xi
        Ph = (xi + R(A_hi) ** 2 * w ** 2 / R(m0l) ** 2 + 5 * R(A_hi) * w * xi / R(m0l) + 6 * xi ** 2
              + (R(A_hi) ** 2 * w ** 2 * R(m0h) + R(A_hi) * w * xi * (2 * R(ym) * R(m0h) - R(m0l) ** 2)) / R(M)
              + R(cV) * (R(k) + kap) * xi ** 2)
        f = sp.Poly(sp.expand(R(k) * Ph.subs(xi, x_ / R(k))), x_)
        a, b, cc = (Fr(int(sp.numer(f.coeff_monomial(m))), int(sp.denom(f.coeff_monomial(m)))) for m in (1, x_, x_ ** 2))
        v = quad_sup1(a, b, cc, X)
        if not v < 1: return False, ('m0', float(k), float(v))
    # ---- tau-branch.  w >= 0 on every family (needed for monotonicity in A): (cap(k) - 3) X / k <= 1 at klo, kmax
    for k in (klo, kmax): assert (cap(k) - 3) * X / k <= 1
    assert 2 * ym - tau > 0
    xi, yy = sp.symbols('xi y')
    def Phi_tau(Rh):
        w = 1 - (yy - 3) * xi; A_ = R(A_hi); ta = R(tau)
        return (xi + A_ ** 2 * w ** 2 / ta ** 2 + 5 * A_ * w * xi / ta + 6 * xi ** 2
                + A_ * w * ta * (A_ * w + (2 * yy - ta) * xi) / R(M) + R(Rh) * yy * xi ** 2)
    # F1, F2: fixed k, t = y
    for fam, k in (('F1', kmax), ('F2', klo)):
        for a, b, r in Rh_pieces(ym, cap(k), yo):
            f = sp.Poly(sp.expand(R(k) * Phi_tau(r).subs(xi, x_ / R(k)) - 1).subs(yy, t_), x_)
            Ac, Bc, Cc = f.coeff_monomial(1), f.coeff_monomial(x_), f.coeff_monomial(x_ ** 2)
            ok, info = quad_neg(Ac, Bc, Cc, a, b, R(X))
            if not ok: return False, (fam, float(a), float(b), info)
    # F3: y = cap(k), t = k in [klo, kmax]; multiply by k > 0
    kcuts = [Fr(22, 31) * s * yo - 6 for s, _ in STEPS]
    pts = [klo] + [kc for kc in kcuts if klo < kc < kmax] + [kmax]
    for a, b in zip(pts, pts[1:]):
        s = cap(a) / yo; r = RLAST
        for lim, rv in STEPS:
            if s < lim: r = rv; break
        kk = t_
        e = sp.expand(kk * (kk * Phi_tau(r).subs(xi, x_ / kk) - 1)).subs(yy, R(Fr(31, 22)) * (kk + 6))
        e = sp.expand(sp.cancel(sp.expand(e)))
        f = sp.Poly(e, x_)
        Ac, Bc, Cc = (sp.expand(f.coeff_monomial(m)) for m in (1, x_, x_ ** 2))
        ok, info = quad_neg(Ac, Bc, Cc, a, b, R(X))
        if not ok: return False, ('F3', float(a), float(b), info)
    # ---- Case 2: C2J, q = 3, (dl_min, u, e) = (4/15, 8, 7), cap (31/22)(kmax + 6), 16 pieces
    lam = Fr(lam); dl = lam + (1 - lam) * Fr(4, 15); rho = lam / dl
    E = lam * 4 + (1 - lam) * 8; U = lam + (1 - lam) * 8; bb = E - U / 2
    T = Fr(T); ymax = min(cap(kmax), T * kmax + 3)
    Yh = lambda y: A_hi * (T * kmax + 3 - y)          # upper bound of Ybar(y) (Ybar >= 0 on [ym, ymax])
    Zh = lambda y: Yh(y) + 2 * rho * y
    assert T * kmax + 3 - ymax >= 0
    u1 = root_bounds(P['m0_lo'], 2)[0]                  # <= sqrt(m0)
    sMl, sMh = P['sM_lo'], P['sM_hi']
    sMt_lo = root_bounds(M * tau, 2)[0]                 # <= sqrt(M tau)
    for j in range(16):
        ya = ym + (ymax - ym) * j / 16; yb = ym + (ymax - ym) * (j + 1) / 16
        if Yh(ya) <= P['m0_lo']: continue                # Ybar(ya) <= m0 for sure: r = 0 only
        th = Psi(max(Zh(ya), Zh(yb)), tau) / (2 * M)
        if not th < 1: return False, ('C2 i', j)
        yhat = min(tau, Yh(ya)); g = 1 - rho * yhat * yb / M
        if not (g > 0 and dl * dl * (M / yhat) * g * g >= E * E): return False, ('C2 ii', j)
        uh2 = min(tau, Yh(ya) / 2)
        if uh2 >= P['m0_lo']:
            u2 = root_bounds(uh2, 2)[1]
            for y in (ya, yb):
                Yv, Zv = Yh(y), Zh(y); u = t_
                Glo = R(dl) * (R(sMl) * u - R(Zv) * u ** 3 / (2 * R(sMl)) + u ** 5 / (2 * R(sMh))) - R(U) / 2 * R(Yv) - R(bb) * u ** 2
                if not poly_pos_on_u(Glo, u1, u2): return False, ('C2 iii', j, float(y))
        if tau <= Yh(ya) / 2:
            for y in (ya, yb):
                thy = Psi(Zh(y), tau) / (2 * M)
                gt = dl * (1 - thy) * sMt_lo - U / 2 * Yh(y) - bb * tau
                if not (1 - thy > 0 and gt >= 0): return False, ('C2 iv', j)
    return True, None

# ------------------------------------------------------------------ X6C
def x6c_check(c, n, T):
    P = common(c, n, Fr(n)); M = P['M']; A_hi, A_lo = P['A_hi'], P['A_lo']
    m0l, m0h = P['m0_lo'], P['m0_hi']; tau = M / (2 * n); T = Fr(T)
    if not (tau * tau >= 2 * n and m0h <= tau): return False, 'side'
    # (A)
    vA1 = n * (A_hi ** 2 / tau ** 2 + A_hi ** 2 * tau / M) + max(Fr(0), 1 - A_lo / tau - A_lo * tau ** 2 / M) / T
    vA2 = n * (A_hi ** 2 / m0l ** 2 + A_hi ** 2 * m0h / M) + max(Fr(0), 1 - A_lo / m0h - A_lo * m0l ** 2 / M) / T
    if not (vA1 < 1 and vA2 < 1): return False, ('A', float(vA1), float(vA2))
    # (B): omega'(M0) = min(((1 + 1/sigma)/M)^(1/3), 1/(M^(1/3) - 1)), sigma = sqrt(M/n)
    om_hi = min(root_bounds((1 + 1 / P['sig_lo']) / M, 3)[1], 1 / (m0l - 1))
    c1_lo = root_bounds(Fr(n * n), 3)[0]
    assert om_hi < 1 and c1_lo > 1
    vB = (1 + Fr(3) * n * n / (2 * n * (c1_lo - 1) ** 2) / (1 - om_hi) + A_hi * n * n / (2 * n * n)) / T
    if not vB < 1: return False, ('B', float(vB))
    # (C2)
    Yh = T * n * A_hi; th = Psi(Yh, tau) / (2 * M)
    if not th < 1: return False, ('theta', float(th))
    uh2 = min(tau, Yh / 2)
    if uh2 >= m0l:
        u1 = root_bounds(m0l, 2)[0]; u2 = root_bounds(uh2, 2)[1]; u = t_
        Glo = R(P['sM_lo']) * u - R(Yh) * u ** 3 / (2 * R(P['sM_lo'])) + u ** 5 / (2 * R(P['sM_hi'])) - R(Yh) / 2 - u ** 2 / 2
        if not poly_pos_on_u(Glo, u1, u2): return False, 'G'
    if tau <= Yh / 2:
        gt = root_bounds(M * tau, 2)[0] * (1 - th) - Yh / 2 - tau / 2
        if not gt >= 0: return False, ('Gt', float(gt))
    return True, None

if __name__ == '__main__':
    row = sys.argv[1]; c = Fr(sys.argv[2]); lo, hi = int(sys.argv[3]), int(sys.argv[4]); t0 = time.time(); bad = []
    if row == 'd3y':
        T, lam = Fr(sys.argv[5]), Fr(sys.argv[6])
        for n in range(lo, hi + 1):
            ok, info = d3y_check(c, n, T, lam)
            if not ok: bad.append((n, info))
        print('ref2_exact D3Y c=%s (T, lam)=(%s, %s), every n in [%d, %d]: %s; %.0f s'
              % (c, T, lam, lo, hi, ('not certified: %s' % bad) if bad else 'certified PASS for every n', time.time() - t0), flush=True)
    else:
        T = Fr(sys.argv[5])
        for n in range(lo, hi + 1):
            ok, info = x6c_check(c, n, T)
            if not ok: bad.append((n, info))
        print('ref2_exact X6C c=%s T=%s, every n in [%d, %d]: %s; %.0f s'
              % (c, T, lo, hi, ('not certified: %s' % bad) if bad else 'certified PASS for every n', time.time() - t0), flush=True)
