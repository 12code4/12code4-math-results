"""Audit 2026-12-08: independent checks of the all-d argument (Section 'All dimensions').
Own code.  Parts:
  T  Taylor coefficients of f by exact rational power series (own series class)
  C  Lemma C: E(s) >= 0 on (0,1/4] by exact Sturm/real-root counting in sympy
     + the actual condition W q^-mu >= q-1 in ball arithmetic at s = 1/(2d), d = 2..400
  K  exact/ball evaluation of F_d(W,q)/(Wq) for d = 2..400 vs Theorems 1, 2
  M  circle bound M_3 on |z| = 1/26 in rigorous ball arithmetic (python-flint acb)
  R  real-axis remark
usage: python3 uniform_check.py [T] [C] [K] [M narcs] [R]
"""
import sys, time
from fractions import Fraction as Fr
parts = sys.argv[1:] or ['T', 'C', 'K', 'R']

# ---------------- exact truncated power series ----------------
NT = 9
class S:
    def __init__(self, c): self.c = [Fr(v) for v in c][:NT] + [Fr(0)] * (NT - len(c))
    def __add__(a, b): b = b if isinstance(b, S) else S([b]); return S([x + y for x, y in zip(a.c, b.c)])
    __radd__ = __add__
    def __neg__(a): return S([-x for x in a.c])
    def __sub__(a, b): return a + (-(b if isinstance(b, S) else S([b])))
    def __rsub__(a, b): return (-a) + b
    def __mul__(a, b):
        if not isinstance(b, S): return S([x * Fr(b) for x in a.c])
        r = [Fr(0)] * NT
        for i, x in enumerate(a.c):
            if x:
                for j in range(NT - i): r[i + j] += x * b.c[j]
        return S(r)
    __rmul__ = __mul__
    def inv(a):
        assert a.c[0] != 0
        r = [Fr(0)] * NT; r[0] = 1 / a.c[0]
        for n in range(1, NT):
            r[n] = -sum(a.c[k] * r[n - k] for k in range(1, n + 1)) / a.c[0]
        return S(r)
    def __truediv__(a, b): return a * (b.inv() if isinstance(b, S) else Fr(1) / Fr(b))
    def __pow__(a, k):
        r = S([1])
        for _ in range(k): r = r * a
        return r
    def shift_down(a):  # divide by s (requires c0 = 0)
        assert a.c[0] == 0
        return S(a.c[1:] + [Fr(0)])
def slog(a):  # log of series with c0 = 1
    assert a.c[0] == 1
    u = a - 1; r = S([0]); p = S([1])
    for k in range(1, NT):
        p = p * u; r = r + p * Fr((-1) ** (k + 1), k)
    return r
def sexp(a):  # exp of series with c0 = 0
    assert a.c[0] == 0
    r = S([1]); p = S([1])
    for k in range(1, NT):
        p = p * a * Fr(1, k); r = r + p
    return r

if 'T' in parts:
    NT = 9
    s = S([0, 1])
    W = s + Fr(9, 2) * s * s
    q = 1 + s + Fr(7, 2) * s ** 2 - 10 * s ** 3
    Q = 1 + 2 * W + q * W * W
    y = q * W / (1 + q * W)
    pi1 = (2 * W + 2 * q * W * W) / Q
    pi2 = 2 * q * W * W / Q
    # m * X with m = 1/(2s) - 1 and X(0) = 0
    def mtimes(X): return X.shift_down() * Fr(1, 2) - X
    mlnQ = mtimes(slog(Q))
    D1 = y + mtimes(pi1)
    D2 = -(y * y) + mtimes(pi2 - pi1 * pi1)
    D3 = 2 * y ** 3 + mtimes(2 * pi1 ** 3 - 3 * pi1 * pi2)
    D4 = -6 * y ** 4 + mtimes(12 * pi1 ** 2 * pi2 - 3 * pi2 ** 2 - 6 * pi1 ** 4)
    R2 = D2 + D1 * D1
    R3 = D3 + 3 * D1 * D2 + D1 ** 3
    R4 = D4 + 4 * D1 * D3 + 3 * D2 * D2 + 6 * D1 * D1 * D2 + D1 ** 4
    L = slog(q)
    corr = 1 - L * R2 * Fr(1, 2) + L * L * Fr(1, 8) * (R4 + 4 * R3 + 2 * R2)
    expo = slog(1 + q * W) + mlnQ - 1
    f = sexp(expo) * corr / (q * (1 + Fr(9, 2) * s))
    print("[T] f coefficients:", [str(c) for c in f.c[:6]])
    print("[T] paper: 1, -3, 53/24, 189/16, 162263/1440 ->",
          f.c[:5] == [Fr(1), Fr(-3), Fr(53, 24), Fr(189, 16), Fr(162263, 1440)])
    # family claim in Remarks: s^2 coefficient a^2/2 - 3a - 3b/2 + 65/6 (W = s + a s^2, q = 1 + s + b s^2)
    import sympy as sp
    A, Bb = sp.symbols('a b')

# ---------------- sympy-based exact checks ----------------
if 'C' in parts or 'Tfam' in parts:
    import sympy as sp
    s = sp.symbols('s', positive=True)

if 'Tfam' in parts:
    a, b = sp.symbols('a b')
    W = s + a * s ** 2; q = 1 + s + b * s ** 2
    m = 1 / (2 * s) - 1
    Q = 1 + 2 * W + q * W ** 2
    y = q * W / (1 + q * W); pi1 = (2 * W + 2 * q * W ** 2) / Q; pi2 = 2 * q * W ** 2 / Q
    D1 = y + m * pi1; D2 = -y ** 2 + m * (pi2 - pi1 ** 2)
    D3 = 2 * y ** 3 + m * (2 * pi1 ** 3 - 3 * pi1 * pi2)
    D4 = -6 * y ** 4 + m * (12 * pi1 ** 2 * pi2 - 3 * pi2 ** 2 - 6 * pi1 ** 4)
    R2 = D2 + D1 ** 2; R3 = D3 + 3 * D1 * D2 + D1 ** 3
    R4 = D4 + 4 * D1 * D3 + 3 * D2 ** 2 + 6 * D1 ** 2 * D2 + D1 ** 4
    L = sp.log(q)
    corr = 1 - L / 2 * R2 + L ** 2 / 8 * (R4 + 4 * R3 + 2 * R2)
    f = sp.exp(sp.log(1 + q * W) + m * sp.log(Q) - 1) * corr / (q * W / s)
    ser = sp.series(f, s, 0, 3).removeO()
    c2 = sp.simplify(sp.expand(ser).coeff(s, 2))
    print("[Tfam] s^2 coefficient of f:", sp.expand(c2), " paper: a^2/2 - 3a - 3b/2 + 65/6 ->",
          sp.simplify(c2 - (a ** 2 / 2 - 3 * a - 3 * b / 2 + sp.Rational(65, 6))) == 0)
    # condition W q^-mu - (q-1) to second order
    mu = q * W / (1 + q * W) + m * 2 * W * (1 + q * W) / (1 + 2 * W + q * W ** 2)
    cond = sp.series(W * sp.exp(-mu * sp.log(q)) - (q - 1), s, 0, 4).removeO()
    print("[Tfam] W q^-mu - (q-1) =", sp.factor(sp.expand(cond)))

if 'C' in parts:
    t0 = time.time()
    W = s + sp.Rational(9, 2) * s ** 2
    q = 1 + s + sp.Rational(7, 2) * s ** 2 - 10 * s ** 3
    t = q - 1
    rho = W / (q - 1) - 1
    m = 1 / (2 * s) - 1
    mu = q * W / (1 + q * W) + m * 2 * W * (1 + q * W) / (1 + 2 * W + q * W ** 2)
    E = rho - rho ** 2 / 2 + rho ** 3 / 3 - rho ** 4 / 4 - mu * (t - t ** 2 / 2 + t ** 3 / 3)
    E = sp.together(sp.cancel(E))
    num, den = sp.fraction(E)
    num = sp.Poly(sp.expand(num), s); den = sp.Poly(sp.expand(den), s)
    # strip powers of s
    def strip(p):
        k = 0
        while p.eval(0) == 0:
            p = sp.Poly(sp.cancel(p.as_expr() / s), s); k += 1
        return p, k
    n1, kn = strip(num); dd, kd = strip(den)
    print(f"[C] E = s^{kn-kd} * n1/D, deg n1 = {n1.degree()}, n1(0) = {n1.eval(0)}, deg D = {dd.degree()}, D(0) = {dd.eval(0)}")
    lc = sp.Rational(1, 4)
    print(f"[C] real roots of n1 in [0,1/4]: {n1.count_roots(0, lc)};  of D in [0,1/4]: {dd.count_roots(0, lc)};"
          f" sign n1(1/4) = {sp.sign(n1.eval(lc))}, D(1/4) = {sp.sign(dd.eval(lc))}, n1(0)/D(0) sign = {sp.sign(n1.eval(0)/dd.eval(0))}")
    # normalisation-free comparison with the paper (deg 27, n1(0) = 6144) after making n1 primitive
    print("[C] primitive n1(0) =", sp.Poly(n1.as_expr(), s).primitive()[1].eval(0), " content:", n1.primitive()[0])
    print(f"[C] time {time.time()-t0:.1f}s")

# ---------------- ball arithmetic ----------------
if any(p in parts for p in ('K', 'M', 'R', 'C')):
    from flint import arb, acb, ctx
    ctx.prec = 256
    E1 = arb(1).exp()

if 'C' in parts or 'K' in parts:
    def params(d):
        s = arb(1) / (2 * d)
        W = s + arb(9) / 2 * s * s
        q = 1 + s + arb(7) / 2 * s * s - 10 * s ** 3
        return s, W, q
    print("[C/K] d, condition margin Wq^-mu-(q-1), Lambda, K, K - 3 (Thm1), K - (53/24+15/(2d)) (Thm2)")
    worst1 = worst2 = None
    viol = []
    t0 = time.time()
    for d in list(range(2, 61)) + [80, 100, 150, 200, 300, 400]:
        s, W, q = params(d)
        mu = q * W / (1 + q * W) + (d - 1) * 2 * W * (1 + q * W) / (1 + 2 * W + q * W * W)
        cond = W * (-(mu * q.log())).exp() - (q - 1)
        # F_d(W,q) = sum_j c_j W^j q^{-C(j,2)} with c_j = [z^j](1+qz)(1+2z+qz^2)^{d-1}, exact poly in arb
        poly = [arb(1)]
        base = [arb(1), arb(2), q]
        for _ in range(d - 1):
            new = [arb(0)] * (len(poly) + 2)
            for i, c in enumerate(poly):
                for j, bcoef in enumerate(base): new[i + j] += c * bcoef
            poly = new
        poly2 = [arb(0)] * (len(poly) + 1)
        for i, c in enumerate(poly):
            poly2[i] += c; poly2[i + 1] += c * q
        F = arb(0)
        for j, c in enumerate(poly2):
            F += c * W ** j * q ** (-(j * (j - 1) // 2))
        Lam = F / (W * q)
        K = 2 * d * (Lam - (2 * d - 3) * E1) / E1
        m1 = K - 3; m2 = K - (arb(53) / 24 + arb(15) / (2 * d))
        if not (cond > 0) : viol.append(('cond', d))
        if not (m2 < 0): viol.append(('thm2', d))
        if d <= 12 or d in (13, 20, 30, 40, 60, 100, 200, 400):
            print(f"  d={d:3d} cond>0:{cond > 0} ({cond.mid().str(5)})  Lambda={Lam.mid().str(12)}  K={K.mid().str(8)} rad {K.rad().str(3)}"
                  f"  K-3<0:{m1 < 0}  Thm2 margin {(-m2).mid().str(6)}")
    print("[C/K] dimensions where the ball check does NOT certify cond>0 or Thm 2:", viol, f"time {time.time()-t0:.0f}s")

if 'R' in parts or 'M' in parts:
    from flint import arb, acb
    def fval(z):
        """f(z) for z an acb (ball); same formula as the paper."""
        W = z + acb(9) / 2 * z * z
        q = 1 + z + acb(7) / 2 * z * z - 10 * z * z * z
        m = 1 / (2 * z) - 1
        Q = 1 + 2 * W + q * W * W
        y = q * W / (1 + q * W)
        pi1 = (2 * W + 2 * q * W * W) / Q
        pi2 = 2 * q * W * W / Q
        D1 = y + m * pi1; D2 = -y * y + m * (pi2 - pi1 * pi1)
        D3 = 2 * y ** 3 + m * (2 * pi1 ** 3 - 3 * pi1 * pi2)
        D4 = -6 * y ** 4 + m * (12 * pi1 ** 2 * pi2 - 3 * pi2 ** 2 - 6 * pi1 ** 4)
        R2 = D2 + D1 * D1; R3 = D3 + 3 * D1 * D2 + D1 ** 3
        R4 = D4 + 4 * D1 * D3 + 3 * D2 * D2 + 6 * D1 * D1 * D2 + D1 ** 4
        L = q.log()
        corr = 1 - L / 2 * R2 + L * L / 8 * (R4 + 4 * R3 + 2 * R2)
        return ((1 + q * W).log() + m * Q.log() - 1).exp() * corr / (q * (1 + acb(9) / 2 * z))
    def g(z): return fval(z) - 1 + 3 * z - acb(53) / 24 * z * z

if 'R' in parts:
    from mpmath import mp
    best = (0, None); viol = 0
    N = 4000
    for i in range(1, N + 1):
        sv = arb(i) / (4 * N)         # s in (0, 1/4]
        val = g(acb(sv)).real / sv ** 3
        if val.mid() > best[0]: best = (float(val.mid()), float(sv.mid()))
        if not (val < 15): viol += 1
    print(f"[R] real axis: max of g(s)/s^3 on grid of {N} points in (0,1/4] = {best[0]:.4f} at s = {best[1]:.4f}; grid points with g/s^3 not < 15: {viol}")

if 'M' in parts:
    import math
    narcs = int(parts[parts.index('M') + 1]) if len(parts) > parts.index('M') + 1 else 20000
    r = arb(1) / 26
    pi = arb.pi()
    t0 = time.time()
    worst = arb(0); worst_i = -1; ub = 0.0
    # upper half circle, theta in [0, pi], narcs arcs; ball = box around arc midpoint with half-width >= r*dtheta/2
    for i in range(narcs):
        th = (arb(i) + arb(1) / 2) * pi / narcs
        c = acb(r * th.cos(), r * th.sin())
        h = (r * pi / narcs / 2 * arb(1.0000001)).mid()   # chord radius bound r*dtheta/2, slightly enlarged
        hr = float(h) * 1.000001
        box = acb(arb(c.real.mid(), hr), arb(c.imag.mid(), hr))
        u = float((abs(g(box)) * 26 ** 3).upper())
        if u > ub: ub, worst_i = u, i
    # also point values on a fine grid (lower bound / sanity)
    pts = max(abs(g(acb(r * (arb(k) * pi / 2000).cos(), r * (arb(k) * pi / 2000).sin()))).mid() for k in range(2001))
    print(f"[M] rigorous upper bound on M_3 from {narcs} arcs (upper half; lower half by conjugate symmetry): {ub:.6f} "
          f"(worst arc {worst_i}); point max 26^3*|g| on 2001 points: {float(pts) * 26**3:.6f}; time {time.time()-t0:.0f}s")
