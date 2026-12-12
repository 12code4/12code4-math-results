"""Uniform (all-d) step for the polycube growth-constant bound (JOURNAL Entry 3).

Parameters, as functions of s = 1/(2d):
    W(s) = s + (9/2) s^2,        q(s) = 1 + s + (7/2) s^2 - 10 s^3.

Simplified theorem (Entry 1): if q >= 1 and W q^(-mu) >= q - 1, then lambda_d <= F_d(W,q)/(W q), where
    F_d = sum_j c_j W^j q^(-C(j,2)),  sum_j c_j z^j = G(z) = (1+qz)(1+2z+qz^2)^(d-1),
    mu  = qW/(1+qW) + (d-1) * 2W(1+qW)/(1+2W+qW^2).
With e^(-u) <= 1 - u + u^2/2 (u >= 0):  F_d <= G(W) * corr, so lambda_d <= (e/s) f(s), where
    f(s)  = exp(log G(W) - 1) * corr / (q * (1 + (9/2)s)),
    corr  = 1 - (L/2) R2 + (L^2/8)(R4 + 4 R3 + 2 R2),   L = log q,   Rk = W^k G^(k)(W)/G(W),
and d - 1 is replaced by m = 1/(2s) - 1, which makes f an analytic function of s near 0.

Subcommands
    series [N]        exact Taylor coefficients of f at s = 0 (rational power-series arithmetic)
    constraint        exact proof (Sturm) that q >= 1 and W q^(-mu) >= q - 1 for 0 < s <= 1/4
    circle D0 [T [N]] ball arithmetic: certify M_N(r) = max_{|z|=r} |f(z) - (first N Taylor terms)| / r^N <= T, r = 1/(2 D0);
                      default N = 3, i.e. |f(z) - 1 + 3z - (53/24)z^2| / r^3
    table D1 D2       exact F_d/(Wq) for d = D1..D2, compared with the uniform bound (sanity check)
    table_ball D1 D2  the same comparison in ball arithmetic (fast; d up to a few thousand)
    assemble CERTS [K] all-d statement: uniform step for d >= 13 plus the exact certificates for d = 2..12
"""
import sys
from fractions import Fraction as Fr

A = Fr(9, 2)      # W = s + A s^2
B2 = Fr(7, 2)     # q = 1 + s + B2 s^2 - C3 s^3
C3 = Fr(10)
C2F = Fr(53, 24)  # second Taylor coefficient of f (proved by `series`)


# ----------------------------------------------------------------------------------------------
# f for any ring element s supporting + - * / and .log() .exp()  (acb, acb_series, arb)
# ----------------------------------------------------------------------------------------------
def f_generic(s, one, const):
    """one: the ring's 1; const(Fraction) -> ring constant."""
    w = one + const(A) * s                       # W / s
    W = s * w
    q = one + s + const(B2) * s * s - const(C3) * s * s * s
    m = one / (s + s) - one
    u = one + q * W
    P = one + W + W + q * W * W
    x = q * W / u
    pi1 = (W + W + q * W * W * const(Fr(2))) / P  # W P'(W)/P(W)
    pi2 = (q * W * W * const(Fr(2))) / P          # W^2 P''(W)/P(W)
    l1 = pi1
    l2 = pi2 - pi1 * pi1
    l3 = pi1 * pi1 * pi1 * const(Fr(2)) - pi1 * pi2 * const(Fr(3))
    l4 = pi1 * pi1 * pi2 * const(Fr(12)) - pi2 * pi2 * const(Fr(3)) - pi1 * pi1 * pi1 * pi1 * const(Fr(6))
    D1 = x + m * l1
    D2 = m * l2 - x * x
    D3 = x * x * x * const(Fr(2)) + m * l3
    D4 = m * l4 - x * x * x * x * const(Fr(6))
    R2 = D2 + D1 * D1
    R3 = D3 + D1 * D2 * const(Fr(3)) + D1 * D1 * D1
    R4 = D4 + D1 * D3 * const(Fr(4)) + D2 * D2 * const(Fr(3)) + D1 * D1 * D2 * const(Fr(6)) + D1 * D1 * D1 * D1
    L = q.log()
    corr = one - L * R2 * const(Fr(1, 2)) + L * L * (R4 + R3 * const(Fr(4)) + R2 * const(Fr(2))) * const(Fr(1, 8))
    logG = u.log() + m * P.log()
    return (logG - one).exp() * corr / (q * w)


# ----------------------------------------------------------------------------------------------
# exact truncated power series over Q (independent of sympy)
# ----------------------------------------------------------------------------------------------
class QS:
    N = 6

    def __init__(self, c):
        c = [Fr(x) for x in c][:QS.N]
        self.c = c + [Fr(0)] * (QS.N - len(c))

    def __add__(self, o): return QS([a + b for a, b in zip(self.c, o.c)])
    def __sub__(self, o): return QS([a - b for a, b in zip(self.c, o.c)])

    def __mul__(self, o):
        r = [Fr(0)] * QS.N
        for i, a in enumerate(self.c):
            if a:
                for j in range(QS.N - i):
                    r[i + j] += a * o.c[j]
        return QS(r)

    def inv(self):
        a = self.c
        assert a[0] != 0
        r = [Fr(0)] * QS.N
        r[0] = 1 / a[0]
        for n in range(1, QS.N):
            r[n] = -sum(a[k] * r[n - k] for k in range(1, n + 1)) / a[0]
        return QS(r)

    def __truediv__(self, o): return self * o.inv()

    def shift_down(self):
        """self / s, for a series with zero constant term."""
        assert self.c[0] == 0
        return QS(self.c[1:] + [Fr(0)])   # NB: loses one order of accuracy; callers raise N by one

    def log(self):
        a = self.c
        assert a[0] == 1
        r = [Fr(0)] * QS.N   # n a_n = sum_{k=1..n} k r_k a_{n-k}
        for n in range(1, QS.N):
            r[n] = (n * a[n] - sum(k * r[k] * a[n - k] for k in range(1, n))) / n
        return QS(r)

    def exp(self):
        a = self.c
        assert a[0] == 0
        r = [Fr(0)] * QS.N
        r[0] = Fr(1)
        for n in range(1, QS.N):
            r[n] = sum(k * a[k] * r[n - k] for k in range(1, n + 1)) / n
        return QS(r)


def f_series(N):
    """Exact Taylor coefficients c_0..c_{N-1} of f.  m = 1/(2s) - 1 is handled by an explicit shift:
    every product m * y below has y = O(s), so m*y = (1/2 - s) * (y/s)."""
    QS.N = N + 1                      # one spare order, consumed by shift_down
    one = QS([1]); s = QS([0, 1])
    cst = lambda x: QS([x])
    half_minus_s = QS([Fr(1, 2), -1])
    mtimes = lambda y: half_minus_s * y.shift_down()
    w = QS([1, A]); W = s * w
    q = QS([1, 1, B2, -C3])
    u = one + q * W
    P = one + W + W + q * W * W
    x = q * W / u
    pi1 = (W + W + q * W * W * cst(2)) / P
    pi2 = (q * W * W * cst(2)) / P
    l1 = pi1
    l2 = pi2 - pi1 * pi1
    l3 = pi1 * pi1 * pi1 * cst(2) - pi1 * pi2 * cst(3)
    l4 = pi1 * pi1 * pi2 * cst(12) - pi2 * pi2 * cst(3) - pi1 * pi1 * pi1 * pi1 * cst(6)
    D1 = x + mtimes(l1)
    D2 = mtimes(l2) - x * x
    D3 = x * x * x * cst(2) + mtimes(l3)
    D4 = mtimes(l4) - x * x * x * x * cst(6)
    R2 = D2 + D1 * D1
    R3 = D3 + D1 * D2 * cst(3) + D1 * D1 * D1
    R4 = D4 + D1 * D3 * cst(4) + D2 * D2 * cst(3) + D1 * D1 * D2 * cst(6) + D1 * D1 * D1 * D1
    L = q.log()
    corr = one - L * R2 * cst(Fr(1, 2)) + L * L * (R4 + R3 * cst(4) + R2 * cst(2)) * cst(Fr(1, 8))
    logG = u.log() + mtimes(P.log())
    assert logG.c[0] == 1
    f = (logG - one).exp() * corr / (q * w)
    return f.c[:N]


# ----------------------------------------------------------------------------------------------
# constraint lemma, exact
# ----------------------------------------------------------------------------------------------
def constraint():
    """Prove: for 0 < s <= 1/4,  q > 1  and  mu * log q <= log(W/(q-1)),  i.e.  W q^(-mu) >= q - 1.
    Uses  log(1+t) <= t - t^2/2 + t^3/3  (t >= 0)  and  log(1+rho) >= rho - rho^2/2 + rho^3/3 - rho^4/4  (rho >= 0),
    with t = q - 1 and 1 + rho = W/(q-1); the remaining inequality is rational in s and is settled by Sturm sequences."""
    import sympy as sp
    s = sp.symbols('s')
    a, b2, c3 = sp.Rational(A), sp.Rational(B2), sp.Rational(C3)
    W = s + a * s**2
    t = s + b2 * s**2 - c3 * s**3          # q - 1
    q = 1 + t
    den1 = sp.expand(t / s)                # 1 + (7/2)s - 10 s^2
    rho = sp.cancel(W / t - 1)             # = (s + 10 s^2)/den1
    mu = q * W / (1 + q * W) + (1 / (2 * s) - 1) * 2 * W * (1 + q * W) / (1 + 2 * W + q * W**2)
    lhs = mu * (t - t**2 / 2 + t**3 / 3)
    rhs = rho - rho**2 / 2 + rho**3 / 3 - rho**4 / 4
    E = sp.together(sp.cancel(rhs - lhs))
    num, den = sp.fraction(E)
    num = sp.Poly(sp.expand(num), s); den = sp.Poly(sp.expand(den), s)
    lo, hi = sp.Integer(0), sp.Rational(1, 4)
    out = {}
    # positivity of the pieces on (0, 1/4]
    for name, p in (("q-1 over s", sp.Poly(den1, s)), ("denominator", den)):
        roots = p.count_roots(lo, hi)
        val = p.eval(hi)
        out[name] = (roots, val)
        assert roots == 0 and val > 0, name
    # numerator = s^k * n1(s) with n1 > 0 on [0, 1/4]
    k = min(m[0] for m in num.monoms())
    n1 = sp.Poly(sp.cancel(num.as_expr() / s**k), s)
    roots = n1.count_roots(lo, hi)
    assert roots == 0 and n1.eval(0) > 0 and n1.eval(hi) > 0
    lead = sp.series(sp.cancel(rhs - lhs), s, 0, 4)
    return dict(order=k, n1_degree=n1.degree(), n1_at_0=n1.eval(0), n1_roots_in_0_quarter=roots,
                den_roots=out["denominator"][0], qm1_roots=out["q-1 over s"][0], expansion=str(lead))


# ----------------------------------------------------------------------------------------------
# ball arithmetic on the circle |z| = r
# ----------------------------------------------------------------------------------------------
def circle(D0, target, N=3, prec=160, verbose=True):
    """Certify max_{|z| = r} |g(z)| <= target * r^N,  g = f - (c_0 + c_1 z + ... + c_{N-1} z^{N-1}),  r = 1/(2 D0),
    with the exact Taylor coefficients c_k of f (default N = 3: g = f - (1 - 3z + (53/24) z^2)).
    f has real Taylor coefficients, so the upper half circle suffices.  Each arc [t1, t2]*pi is enclosed in a box
    (radius rho = r*pi*(t2-t1)/2 around the arc's midpoint z0) and bounded by the mean-value form
        |g(z)| <= |g(z0)| + rho * sup_box |g'|,
    with g' from length-2 power-series ball arithmetic.  Arcs are bisected until the bound is below the target."""
    from flint import arb, acb, acb_series, ctx
    ctx.prec = prec
    ctx.cap = 2
    r = arb(1) / (2 * D0)
    r3 = r ** N
    tgt = arb(target.numerator) / target.denominator
    cst_ball = lambda x: acb(arb(x.numerator) / x.denominator)
    cst_ser = lambda x: acb_series([cst_ball(x)])
    cs = [cst_ball(c) for c in f_series(N)]

    def taylor(z):          # c_0 + c_1 z + ... (Horner)
        v = acb(0)
        for c in reversed(cs): v = v * z + c
        return v

    def taylor_prime(z):
        v = acb(0)
        for k in range(len(cs) - 1, 0, -1): v = v * z + k * cs[k]
        return v

    def g_mid(z):
        return f_generic(z, acb(1), cst_ball) - taylor(z)

    def gprime_box(zbox):
        zs = acb_series([zbox, acb(1)])
        fs = f_generic(zs, acb_series([acb(1)]), cst_ser)
        return fs[1] - taylor_prime(zbox)

    stack = [(Fr(0), Fr(1))]
    narcs = 0
    worst = arb(0)
    maxdepth = 0
    while stack:
        t1, t2 = stack.pop()
        tm = (t1 + t2) / 2
        ang = arb.pi() * tm.numerator / tm.denominator
        z0 = acb(r * ang.cos(), r * ang.sin())
        rho = (r * arb.pi() * (t2 - t1).numerator / (t2 - t1).denominator / 2).upper()
        box = z0 + acb(arb(0, rho), arb(0, rho))
        for te in (t1, t2):                      # self-check: the box contains both ends of the arc
            ae = arb.pi() * te.numerator / te.denominator
            assert box.contains(acb(r * ae.cos(), r * ae.sin()))
        ok = False
        try:
            bound = (abs(g_mid(z0)).upper() + rho * abs(gprime_box(box)).upper()) / r3
            ok = bool(bound < tgt)
        except (ZeroDivisionError, ValueError):
            ok = False
        if ok:
            narcs += 1
            ub = bound.upper()
            if ub > worst: worst = ub
            d = (t2 - t1).denominator.bit_length() - 1
            maxdepth = max(maxdepth, d)
        else:
            if (t2 - t1) < Fr(1, 2**40):
                raise RuntimeError("target not reached at t = %s" % float(tm))
            stack.append((t1, tm)); stack.append((tm, t2))
    if verbose:
        print("D0 = %d, r = 1/%d, N = %d, target %s: M_%d(r) certified with %d arcs (finest pi/2^%d); max arc bound <= %s"
              % (D0, 2 * D0, N, target, N, narcs, maxdepth, worst.str(12, radius=False)))
    return narcs, worst


# ----------------------------------------------------------------------------------------------
# exact per-d sanity table
# ----------------------------------------------------------------------------------------------
def exact_bound(d):
    """F_d(W,q)/(W q) as an exact rational, for the family at s = 1/(2d)."""
    s = Fr(1, 2 * d)
    W = s + A * s * s
    q = 1 + s + B2 * s * s - C3 * s**3
    c = [Fr(1), q]
    def mul(a, b):
        r = [Fr(0)] * (len(a) + len(b) - 1)
        for i, x in enumerate(a):
            for j, y in enumerate(b):
                r[i + j] += x * y
        return r
    base = [Fr(1), Fr(2), q]; e = d - 1; p = [Fr(1)]
    while e:
        if e & 1: p = mul(p, base)
        e >>= 1
        if e: base = mul(base, base)
    c = mul(c, p)
    F = Fr(0); wj = Fr(1); qinv = 1 / q
    for j, cj in enumerate(c):          # wj = W^j q^{-C(j,2)}
        F += cj * wj
        wj = wj * W * qinv**j
    return F / (W * q)


def table(d1, d2, M3=Fr(15)):
    from flint import arb, ctx
    ctx.prec = 200
    e = arb(1).exp()
    print("d   F_d/(Wq)        K_d = 2d(F_d/(Wq) - (2d-3)e)/e    uniform bound 53/24 + M3/(2d)")
    for d in range(d1, d2 + 1):
        lam = exact_bound(d)
        lam_b = arb(lam.numerator) / lam.denominator
        K = (lam_b - (2 * d - 3) * e) * 2 * d / e
        uni = C2F + M3 / (2 * d)
        flag = "ok" if K < arb(uni.numerator) / uni.denominator else "VIOLATION"
        print(d, lam_b.str(12, radius=False), K.str(8, radius=False), float(uni), flag)


def assemble(certfile, Kall=Fr(3), D0=13, M3=Fr(15)):
    """All-d statement  lambda_d <= (2d-3)e + e*Kall/(2d):
    (i) d >= D0: needs 53/24 + M3/(2d) <= Kall, i.e. d >= M3 / (2 (Kall - 53/24));
    (ii) d < D0: exact certificates (re-verified here with certify.verify_exact), compared with a rational lower bound for e."""
    import json, os
    sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
    from certify import verify_exact
    e_lo = Fr(2718281828, 10**9)            # e = 2.718281828459... > e_lo
    dmin = M3 / (2 * (Kall - C2F))
    print("uniform step gives K <= %s for d >= %s (= %.3f); used for d >= %d: %s" % (Kall, dmin, float(dmin), D0, "ok" if D0 >= dmin else "FAIL"))
    certs = {c["d"]: c for c in json.load(open(certfile))}
    allok = D0 >= dmin
    for d in range(2, D0):
        c = certs[d]
        x, B, q = Fr(c["x"]), Fr(c["B"]), Fr(c["q"])
        ok, worst = verify_exact(d, x, B, q)
        target_lo = (2 * d - 3 + Kall / (2 * d)) * e_lo
        Kd = (1 / x / e_lo - (2 * d - 3)) * 2 * d       # upper bound for the K achieved by this certificate
        good = ok and 1 / x <= target_lo
        allok = allok and good
        print("d=%2d  certificate %s  1/x = %.6f <= (2d-3+%s/(2d))e >= %.6f : %s   K_d <= %.4f"
              % (d, "ok" if ok else "FAIL", float(1 / x), Kall, float(target_lo), "ok" if good else "FAIL", float(Kd)))
    print("second route (simplified bound at W = s + 9s^2/2, q = 1 + s + 7s^2/2 - 10s^3, exact rationals; needs Lemma C):")
    for d in range(2, D0):
        lam = exact_bound(d)
        Kd = (lam / e_lo - (2 * d - 3)) * 2 * d
        good = lam <= (2 * d - 3 + Kall / (2 * d)) * e_lo
        print("d=%2d  F_d/(Wq) = %.6f  K_d <= %.4f  %s" % (d, float(lam), float(Kd), "ok" if good else "above target (certificate needed)"))
    print("ALL-D STATEMENT with K = %s: %s" % (Kall, "ok" if allok else "FAIL"))
    return allok


def table_ball(d1, d2, M3=Fr(15), prec=400):
    """Same comparison as `table`, with rigorous ball arithmetic instead of exact rationals (fast for large d).
    Returns the number of d in [d1, d2] for which  K_d < 53/24 + M3/(2d)  could NOT be certified."""
    from flint import arb, arb_poly, ctx
    ctx.prec = prec
    e = arb(1).exp()
    bad = 0; worst_margin = None
    for d in range(d1, d2 + 1):
        s = arb(1) / (2 * d)
        W = s + arb(9) / 2 * s * s
        q = 1 + s + arb(7) / 2 * s * s - 10 * s * s * s
        G = arb_poly([1, q]) * arb_poly([1, 2, q]) ** (d - 1)
        F = arb(0); wj = arb(1); qinv = 1 / q; qpow = arb(1)      # wj = W^j q^{-C(j,2)}
        for j in range(2 * d):
            F += G[j] * wj
            wj = wj * W * qpow
            qpow = qpow * qinv
        K = (F / (W * q) - (2 * d - 3) * e) * 2 * d / e
        uni = arb(C2F.numerator) / C2F.denominator + arb(M3.numerator) / M3.denominator / (2 * d)
        if not (K < uni): bad += 1
        margin = (uni - K).lower()
        if worst_margin is None or margin < worst_margin: worst_margin = margin; wd = d
    print("d = %d..%d: exact-sum K_d certified below 53/24 + %s/(2d) for all but %d values; smallest margin >= %s at d = %d"
          % (d1, d2, M3, bad, worst_margin.str(6, radius=False), wd))
    return bad


if __name__ == "__main__":
    cmd = sys.argv[1]
    if cmd == "table_ball":
        table_ball(int(sys.argv[2]), int(sys.argv[3]))
        sys.exit(0)
    if cmd == "assemble":
        assemble(sys.argv[2], Fr(sys.argv[3]) if len(sys.argv) > 3 else Fr(3))
        sys.exit(0)
    if cmd == "series":
        N = int(sys.argv[2]) if len(sys.argv) > 2 else 6
        cs = f_series(N)
        for k, c in enumerate(cs):
            print("c_%d = %s  (%.10f)" % (k, c, float(c)))
        assert cs[0] == 1 and cs[1] == -3 and cs[2] == C2F
    elif cmd == "constraint":
        for k, v in constraint().items():
            print(k, "=", v)
        print("constraint lemma: verified exactly on (0, 1/4]")
    elif cmd == "circle":
        D0 = int(sys.argv[2])
        T = Fr(sys.argv[3]) if len(sys.argv) > 3 else Fr(15)
        N = int(sys.argv[4]) if len(sys.argv) > 4 else 3
        circle(D0, T, N)
        if N > 3:           # K(s) <= c_2 + c_3 s + ... + c_{N-1} s^{N-3} + T s^{N-2} at s = 1/(2d), exact rationals
            cs = f_series(N)
            for d in range(D0, D0 + 6):
                s = Fr(1, 2 * d)
                Kd = sum(cs[k] * s**(k - 2) for k in range(2, N)) + T * s**(N - 2)
                print("   d = %d: K <= %.6f" % (d, float(Kd)))
    elif cmd == "table":
        table(int(sys.argv[2]), int(sys.argv[3]))
