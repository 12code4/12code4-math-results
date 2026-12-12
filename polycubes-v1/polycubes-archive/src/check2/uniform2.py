"""Checker's own checks of the lead's uniform step (Entry 3), written from the
statements before reading src/uniform.py and src/referee_uniform/.

Subcommands
  identity   exact: closed form of R_k and of the truncated bound vs the direct
             sums over j at integer d (rational arithmetic).
  symbolic   c_2(a, b) and the expansion of the monotonicity condition, with
             symbolic a, b, c (sympy coefficients in my own series code).
  lemmaC     exact: sign of E(s) on (0, 1/4] (sympy real-root counting).
  perd       exact: F_d(W,q)/(Wq) against the Theorem U bound, d = d0..d1.
  tail       second route to the remainder step: exact Taylor polynomial plus a
             hand-checkable Cauchy tail (no ball arithmetic on a circle).
"""
import sys, time
from gmpy2 import mpq
from c2core import pmul, ppow, slot_poly, F_full, lead_params, mu, E_LO, E_HI, K_upper
from series2 import PS, build, lead_series


# ------------------------------------------------------------------ identity
def closed_R(d, W, q):
    m = d - 1
    x = q * W / (1 + q * W)
    P = 1 + 2 * W + q * W * W
    p1 = (2 * W + 2 * q * W * W) / P
    p2 = 2 * q * W * W / P
    D1 = x + m * p1
    D2 = -x**2 + m * (p2 - p1**2)
    D3 = 2 * x**3 + m * (2 * p1**3 - 3 * p1 * p2)
    D4 = -6 * x**4 + m * (12 * p1**2 * p2 - 3 * p2**2 - 6 * p1**4)
    R2 = D2 + D1**2
    R3 = D3 + 3 * D1 * D2 + D1**3
    R4 = D4 + 4 * D1 * D3 + 3 * D2**2 + 6 * D1**2 * D2 + D1**4
    return D1, R2, R3, R4


def run_identity():
    import mpmath as mp
    mp.mp.dps = 60
    for d in (2, 3, 5, 8, 13, 26, 40):
        W, q = lead_params(d)
        c = slot_poly(q, d - 1, 0)
        G = sum(cj * W**j for j, cj in enumerate(c))
        assert G == (1 + q * W) * (1 + 2 * W + q * W * W) ** (d - 1)
        def fact_moment(k):
            tot = mpq(0)
            for j, cj in enumerate(c):
                ff = 1
                for i in range(k):
                    ff *= (j - i)
                tot += cj * ff * W**j
            return tot / G
        D1, R2, R3, R4 = closed_R(d, W, q)
        assert D1 == fact_moment(1) == mu(d, W, q)
        assert R2 == fact_moment(2) and R3 == fact_moment(3) and R4 == fact_moment(4)
        # sum_j c_j W^j binom(j,2)^2 = G (R4 + 4 R3 + 2 R2)/4
        s2 = sum(cj * W**j * mpq(j * (j - 1), 2) ** 2 for j, cj in enumerate(c))
        assert s2 == G * (R4 + 4 * R3 + 2 * R2) / 4
        # truncated bound vs exact F_d (numerical, 60 digits)
        L = mp.log(mp.mpf(int(q.numerator)) / mp.mpf(int(q.denominator)))
        tomp = lambda v: mp.mpf(int(v.numerator)) / mp.mpf(int(v.denominator))
        trunc = tomp(G) * (1 - L / 2 * tomp(R2) + L**2 / 8 * tomp(R4 + 4 * R3 + 2 * R2))
        exact = tomp(F_full(d, W, q))
        s = mp.mpf(1) / (2 * d)
        fval = trunc / tomp(W * q) * s / mp.e
        print(f"d={d:3d}: R_1..R_4 closed form = factorial moments (exact);  F_d <= truncated: {exact <= trunc}  "
              f"rel. gap {mp.nstr((trunc-exact)/exact, 3)};  f(1/(2d)) = {mp.nstr(fval, 20)}")


# ------------------------------------------------------------------ symbolic
def run_symbolic():
    import sympy as sp
    a, b, c3 = sp.symbols("a b c")
    ps = PS(6, simp=sp.expand, zero=sp.Integer(0), one=sp.Integer(1))
    s = ps.var()
    s2 = ps.mul(s, s)
    W = ps.add(s, ps.scal(a, s2))
    q = ps.add(ps.add(ps.add(ps.const(1), s), ps.scal(b, s2)), ps.scal(c3, ps.mul(s2, s)))
    # mpq constants inside build() are converted on the fly
    import series2
    old = series2.mpq
    series2.mpq = lambda n, d=1: sp.Rational(n, d)
    try:
        out = build(ps, W, q)
    finally:
        series2.mpq = old
    f, cond = out["f"], out["cond"]
    print("f = ", f[0], "+ (", f[1], ") s + (", sp.factor(f[2]), ") s^2 + ...")
    c2 = sp.expand(f[2])
    print("c_2(a,b) - (a^2/2 - 3a - 3b/2 + 65/6) =", sp.expand(c2 - (a**2 / 2 - 3 * a - sp.Rational(3, 2) * b + sp.Rational(65, 6))))
    print("condition  W q^(-mu) - (q-1) = (", cond[0], ") + (", cond[1], ") s + (", sp.expand(cond[2]), ") s^2 + (", sp.expand(cond[3]), ") s^3 + ...")
    on = sp.expand(c2.subs(b, a - 1))
    print("on b = a-1: c_2 =", on, "; minimum at a =", sp.solve(sp.diff(on, a), a), "value", on.subs(a, sp.Rational(9, 2)))
    print("s^3 coefficient of the condition at a=9/2, b=7/2, c=-10:", sp.expand(cond[3]).subs({a: sp.Rational(9, 2), b: sp.Rational(7, 2), c3: -10}))
    print("c_2 at Entry 1's (a,b) = (0,-2):", c2.subs({a: 0, b: -2}))


# -------------------------------------------------------------------- lemmaC
def run_lemmaC():
    import sympy as sp
    s = sp.symbols("s")
    half = sp.Rational(1, 2)
    W = s + sp.Rational(9, 2) * s**2
    q = 1 + s + sp.Rational(7, 2) * s**2 - 10 * s**3
    m = 1 / (2 * s) - 1
    mu_ = q * W / (1 + q * W) + m * 2 * W * (1 + q * W) / (1 + 2 * W + q * W**2)
    t = q - 1
    rho = W / t - 1
    E = rho - rho**2 / 2 + rho**3 / 3 - rho**4 / 4 - mu_ * (t - t**2 / 2 + t**3 / 3)
    num, den = sp.fraction(sp.cancel(sp.together(E)))
    num, den = sp.Poly(num, s), sp.Poly(den, s)
    # strip the power of s from the numerator
    k = 0
    while num.eval(0) == 0:
        num = sp.Poly(sp.cancel(num.as_expr() / s), s)
        k += 1
    print(f"E(s) = s^{k} * n1(s)/D(s);  deg n1 = {num.degree()}, deg D = {den.degree()}")
    print("n1(0) =", num.eval(0), " D(0) =", den.eval(0), " D(1/4) =", den.eval(sp.Rational(1, 4)), " n1(1/4)/D(1/4) =", sp.N(num.eval(sp.Rational(1, 4)) / den.eval(sp.Rational(1, 4)), 12))
    q4 = sp.Rational(1, 4)
    print("real roots of n1 in [0, 1/4]:", num.count_roots(0, q4), ";  of D in [0, 1/4]:", den.count_roots(0, q4))
    sgn = sp.sign(num.eval(0)) * sp.sign(den.eval(sp.Rational(1, 8)))
    print("sign of n1/D on (0, 1/4]:", sgn)
    ser = sp.series(sp.cancel(E), s, 0, 5)
    print("E(s) =", ser)
    # the pieces of the argument
    print("t = q-1 = s*(", sp.factor(sp.cancel(t / s)), "); roots of 1 + 7s/2 - 10 s^2:", [sp.N(r, 6) for r in sp.solve(1 + sp.Rational(7, 2) * s - 10 * s**2, s)])
    print("rho =", sp.factor(sp.cancel(rho)))
    # direct numerical look at the true condition (sanity only)
    import mpmath as mp
    mp.mp.dps = 40
    worst = None
    for i in range(1, 2501):
        sv = mp.mpf(i) / 10000
        Wv = sv + 4.5 * sv**2
        qv = 1 + sv + 3.5 * sv**2 - 10 * sv**3
        mv = 1 / (2 * sv) - 1
        muv = qv * Wv / (1 + qv * Wv) + mv * 2 * Wv * (1 + qv * Wv) / (1 + 2 * Wv + qv * Wv**2)
        slack = (Wv * qv ** (-muv) - (qv - 1)) / sv**2
        if worst is None or slack < worst[0]:
            worst = (slack, sv)
    print("float sanity: min over s = i/10000 (i=1..2500) of [W q^-mu - (q-1)]/s^2 =", mp.nstr(worst[0], 8), "at s =", mp.nstr(worst[1], 6))


# ---------------------------------------------------------------------- perd
def F_upper(d, W, q, J=60):
    """rational upper bound on F_d(W,q): exact terms j <= J, and for j > J
    q^(-binom(j,2)) <= q^(-binom(J+1,2)) with sum_{j>J} c_j W^j = G(W) - partial"""
    if 2 * d - 1 <= J:
        return F_full(d, W, q)
    c = [mpq(1), q]
    c = pmul(c, ppow([mpq(1), mpq(2), q], d - 1, J), J)
    tot = mpq(0); part = mpq(0)
    wj = mpq(1); damp = mpq(1); stepq = mpq(1); qinv = 1 / q
    for j in range(J + 1):
        term = c[j] * wj
        part += term
        tot += term * damp
        wj *= W
        damp *= stepq
        stepq *= qinv
    G = (1 + q * W) * (1 + 2 * W + q * W * W) ** (d - 1)
    assert G >= part
    return tot + damp * (G - part)       # damp is now q^(-binom(J+1,2))


def run_perd(d0, d1, stepd=1):
    t0 = time.time()
    worst = None
    rows = []
    for d in range(d0, d1 + 1, stepd):
        W, q = lead_params(d)
        lam = F_upper(d, W, q) / (W * q)
        K = K_upper(d, lam)                                  # upper bound on K_d
        KU = mpq(53, 24) + mpq(15, 2 * d)                    # Theorem U
        ok = K <= KU
        rows.append((d, K, KU, ok))
        if worst is None or KU - K < worst[1]:
            worst = (d, KU - K)
        if not ok:
            print("FAILS at d =", d, float(K), float(KU))
    show = [r for r in rows if r[0] in (2, 3, 4, 5, 6, 7, 8, 9, 10, 11, 12, 13, 14, 16, 20, 26, 32, 40, 64, 100, 128, 200, 256, 400, 600, 1000, 2000)]
    for d, K, KU, ok in show:
        print(f"d={d:5d}  K_d(simplified, lead's W,q) <= {float(K):.6f}   53/24+15/(2d) = {float(KU):.6f}   below: {ok}   K<=3: {K <= 3}")
    print(f"d = {d0}..{d1} step {stepd}: all below the Theorem U bound: {all(r[3] for r in rows)}; smallest margin in K {float(worst[1]):.4f} at d={worst[0]}  ({time.time()-t0:.0f} s)")


# ---------------------------------------------------------------------- tail
def exp_upper(y, K=40):
    """rational upper bound on exp(y), 0 <= y < K+2"""
    y = mpq(y)
    term = mpq(1); tot = mpq(0)
    for k in range(K + 1):
        tot += term
        term = term * y / (k + 1)
    return tot + term / (1 - y / (K + 2))


def neg_log1m_upper(u):
    """upper bound on -ln(1-u) = sum u^k/k, 0 <= u < 1:  u + u^2/(2(1-u))"""
    u = mpq(u)
    return u + u * u / (2 * (1 - u))


def crude_M(R):
    """hand-checkable upper bound on max_{|s|=R} |f(s)| (every step is a
    triangle inequality; see notes/checker-rederivation.md, section 6)"""
    R = mpq(R)
    wB = R * (1 + mpq(9, 2) * R)                 # |W|
    tB = R + mpq(7, 2) * R**2 + 10 * R**3        # |q - 1|
    qB = 1 + tB
    qWB = qB * wB                                # |qW|
    uB = 2 * wB + qB * wB**2                     # |P - 1|
    assert tB < 1 and qWB < 1 and uB < 1 and mpq(9, 2) * R < 1, "analyticity conditions fail"
    xB = qWB / (1 - qWB)
    p1B = (2 * wB + 2 * qB * wB**2) / (1 - uB)
    p2B = 2 * qB * wB**2 / (1 - uB)
    mB = 1 / (2 * R) + 1
    D1 = xB + mB * p1B
    D2 = xB**2 + mB * (p2B + p1B**2)
    D3 = 2 * xB**3 + mB * (2 * p1B**3 + 3 * p1B * p2B)
    D4 = 6 * xB**4 + mB * (12 * p1B**2 * p2B + 3 * p2B**2 + 6 * p1B**4)
    R2 = D2 + D1**2
    R3 = D3 + 3 * D1 * D2 + D1**3
    R4 = D4 + 4 * D1 * D3 + 3 * D2**2 + 6 * D1**2 * D2 + D1**4
    LB = neg_log1m_upper(tB)
    corrB = 1 + LB / 2 * R2 + LB**2 / 8 * (R4 + 4 * R3 + 2 * R2)
    expoB = mB * neg_log1m_upper(uB) + 1          # |m ln P - 1|
    M = (1 + qWB) * exp_upper(expoB) * corrB / ((1 - tB) * (1 - mpq(9, 2) * R))
    parts = dict(W=wB, qm1=tB, qW=qWB, Pm1=uB, corr=corrB, expo=expoB)
    return M, parts


def f_mp(sv):
    """closed form of f at a complex point (mpmath), for sanity sampling only"""
    import mpmath as mp
    W = sv + 4.5 * sv**2
    q = 1 + sv + 3.5 * sv**2 - 10 * sv**3
    m = 1 / (2 * sv) - 1
    x = q * W / (1 + q * W)
    P = 1 + 2 * W + q * W**2
    p1 = (2 * W + 2 * q * W**2) / P
    p2 = 2 * q * W**2 / P
    D1 = x + m * p1
    D2 = -x**2 + m * (p2 - p1**2)
    D3 = 2 * x**3 + m * (2 * p1**3 - 3 * p1 * p2)
    D4 = -6 * x**4 + m * (12 * p1**2 * p2 - 3 * p2**2 - 6 * p1**4)
    R2 = D2 + D1**2
    R3 = D3 + 3 * D1 * D2 + D1**3
    R4 = D4 + 4 * D1 * D3 + 3 * D2**2 + 6 * D1**2 * D2 + D1**4
    L = mp.log(q)
    corr = 1 - L / 2 * R2 + L**2 / 8 * (R4 + 4 * R3 + 2 * R2)
    return mp.exp(mp.log(1 + q * W) + m * mp.log(P) - 1) * corr / (q * (1 + 4.5 * sv))


def poly_sup_real(coeffs, lo, hi, pieces):
    """rigorous upper bound on sup_{[lo,hi]} sum_k coeffs[k] s^k (lo >= 0):
    on each piece every monomial is monotone, so take the favourable endpoint"""
    best = None
    where = None
    for i in range(pieces):
        a = lo + (hi - lo) * mpq(i, pieces)
        b = lo + (hi - lo) * mpq(i + 1, pieces)
        tot = mpq(0)
        pa = mpq(1); pb = mpq(1)
        for ck in coeffs:
            tot += ck * (pb if ck >= 0 else pa)
            pa *= a; pb *= b
        if best is None or tot > best:
            best, where = tot, (a, b)
    return best, where


def run_tail(N, Rden, smax_den, target):
    """claim checked: for real 0 < s <= 1/smax_den,
           f(s) <= 1 - 3 s + (53/24) s^2 + target * s^3."""
    t0 = time.time()
    R = mpq(1, Rden)
    smax = mpq(1, smax_den)
    c = lead_series(N)
    assert c[0] == 1 and c[1] == -3 and c[2] == mpq(53, 24)
    M, parts = crude_M(R)
    print(f"R = 1/{Rden}: analyticity bounds |W|<={float(parts['W']):.4f} |q-1|<={float(parts['qm1']):.4f} |qW|<={float(parts['qW']):.4f} |P-1|<={float(parts['Pm1']):.4f} (all < 1), |9s/2| = {float(mpq(9,2)*R):.4f}")
    print(f"hand bound M_R = max_|s|=R |f| <= {float(M):.4f}   (|corr| <= {float(parts['corr']):.3f}, |m ln P - 1| <= {float(parts['expo']):.3f})")
    # sampled maximum, sanity only
    import mpmath as mp
    mp.mp.dps = 30
    samp = max(abs(f_mp(mp.mpf(1) / Rden * mp.expjpi(mp.mpf(2 * i) / 2000))) for i in range(2000))
    print(f"   sampled max of |f| on |s| = R (2000 points, floats): {mp.nstr(samp, 8)}  (must be below the hand bound: {samp < float(M)})")
    # consistency of the series with the closed form at a few real points
    for dd in (smax_den // 2 if smax_den % 2 == 0 else smax_den, 20, 50):
        sv = mp.mpf(1) / (2 * dd)
        ser = sum(mp.mpf(int(ck.numerator)) / mp.mpf(int(ck.denominator)) * sv**k for k, ck in enumerate(c))
        print(f"   s = 1/{2*dd}: Taylor polynomial (N={N}) - closed form = {mp.nstr(ser - f_mp(sv), 5)}")
    # tail:  |f(s) - sum_{k<=N} c_k s^k| <= M (s/R)^(N+1)/(1 - s/R),  so
    #        tail/s^3 <= M R^-3 (s/R)^(N-2)/(1 - s/R), increasing in s
    ratio = smax / R
    assert ratio < 1
    tail3 = M / R**3 * ratio ** (N - 2) / (1 - ratio)
    sup, where = poly_sup_real(c[3:], mpq(0), smax, 4096)
    print(f"N = {N}: sup over (0, 1/{smax_den}] of sum_(k=3..N) c_k s^(k-3) <= {float(sup):.6f}  (piece [{float(where[0]):.6f}, {float(where[1]):.6f}]);  tail/s^3 <= {float(tail3):.3e}")
    total = sup + tail3
    print(f"=> for 0 < s <= 1/{smax_den}:  f(s) <= 1 - 3s + (53/24)s^2 + {float(total):.6f} s^3 ;  claim with {target}: {total <= target}")
    # circle |z| = r: bound of |g(z)|/r^3 by Taylor polynomial + tail  (independent look at the lead's M_3)
    r = smax
    Lip = sum((k - 3) * abs(ck) * r ** (k - 4) for k, ck in enumerate(c) if k >= 4)   # |p'| on the disc
    npts = 40000
    mp.iv.dps = 30
    cf = [mp.iv.mpf(int(ck.numerator)) / mp.iv.mpf(int(ck.denominator)) for ck in c[3:]]
    rr = mp.iv.mpf(1) / smax_den
    best = 0
    arg = None
    for i in range(npts // 2 + 1):                     # upper half circle; p(conj z) = conj p(z)
        th = mp.iv.pi * 2 * i / npts
        z = mp.iv.mpc(rr * mp.iv.cos(th), rr * mp.iv.sin(th))
        acc = mp.iv.mpc(0, 0)
        for ck in reversed(cf):
            acc = acc * z + ck
        val = (acc.real**2 + acc.imag**2).b            # upper end of |p|^2
        if val > best:
            best, arg = val, float(2 * mp.pi * i / npts)
    pmax = mp.sqrt(best) + mp.mpf(int(Lip.numerator)) / mp.mpf(int(Lip.denominator)) * mp.pi * mp.mpf(1) / smax_den / npts
    print(f"circle |z| = 1/{smax_den}: max |sum_(k=3..N) c_k z^(k-3)| <= {mp.nstr(pmax, 8)} (interval values at {npts//2+1} points + Lipschitz term), near arg z = {arg:.3f};"
          f"  with tail: M_3 <= {mp.nstr(pmax + mp.mpf(int(tail3.numerator)) / mp.mpf(int(tail3.denominator)), 8)}")
    print(f"({time.time()-t0:.0f} s)")


if __name__ == "__main__":
    mode = sys.argv[1]
    if mode == "identity":
        run_identity()
    elif mode == "symbolic":
        run_symbolic()
    elif mode == "lemmaC":
        run_lemmaC()
    elif mode == "perd":
        run_perd(int(sys.argv[2]), int(sys.argv[3]), int(sys.argv[4]) if len(sys.argv) > 4 else 1)
    elif mode == "tail":
        run_tail(int(sys.argv[2]), int(sys.argv[3]), int(sys.argv[4]), mpq(sys.argv[5]))
