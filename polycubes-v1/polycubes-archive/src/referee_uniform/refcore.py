"""refcore.py -- shared definitions for the blind referee check of the "uniform" step
(polycubes, claims C1-C6).  Written without reading src/uniform.py.

Objects (s real or complex, in the application s = 1/(2d)):
    W = s + (9/2) s^2,   q = 1 + s + (7/2) s^2 - 10 s^3,   m = 1/(2s) - 1,
    G(z) = (1 + q z)(1 + 2z + q z^2)^m,   L = log q,
    R_k = W^k G^(k)(W)/G(W),  corr = 1 - (L/2) R_2 + (L^2/8)(R_4 + 4 R_3 + 2 R_2),
    f(s) = (s/e) G(W) corr/(W q),
    mu(s) = qW/(1+qW) + m 2W(1+qW)/(1+2W+qW^2),   D(s) = W q^(-mu) - (q - 1).

Formula used for R_k (derived by the referee, see notes/referee-uniform.md):
    G(W(1+t))/G(W) = (1 + a t)(1 + b t + c t^2)^m,
        a = qW/(1+qW),  b = 2W(1+qW)/P,  c = qW^2/P,  P = 1+2W+qW^2,
    so R_k = k! (E_k + a E_{k-1}),  E_k = [t^k](1 + b t + c t^2)^m
           = sum_i binom(m,i) [t^k](b t + c t^2)^i.
The exact-series code writes m b = beta, m c = gamma (both analytic at s = 0);
the ball code uses m = 1/(2s) - 1 literally.  The two are compared in selftest.py.

This module only defines functions; run the c*.py scripts (or run_all.sh).
"""
from flint import fmpq, fmpq_series, fmpq_poly, arb, acb, ctx

Q = fmpq
R0 = Q(1, 26)                     # radius in C4/C5
T2 = (Q(1), Q(-3), Q(53, 24))     # claimed Taylor polynomial of f to order 2


# ----------------------------------------------------------------------------
# exact rational power series in s
# ----------------------------------------------------------------------------
def _base_series(cap):
    ctx.cap = cap
    s = fmpq_series([0, 1])
    one = fmpq_series([1])
    u = one + Q(9, 2) * s                    # W = s u
    W = s * u
    q = one + s + Q(7, 2) * s * s - 10 * s * s * s
    A = one + q * W                          # 1 + qW
    P = one + 2 * W + q * W * W              # 1 + 2W + qW^2
    Pinv = P.inv()
    a = q * W * A.inv()
    b = 2 * W * A * Pinv
    c = q * W * W * Pinv
    beta = (one - 2 * s) * u * A * Pinv                    # = m b
    gamma = (one - 2 * s) * q * s * u * u * Pinv * Q(1, 2)  # = m c
    return dict(s=s, one=one, u=u, W=W, q=q, A=A, P=P, a=a, b=b, c=c,
                beta=beta, gamma=gamma)


def series_f(N):
    """Exact Taylor coefficients c_0..c_{N-1} of f at s = 0 (list of fmpq)."""
    cap = N + 3                              # one order is lost in log(P)/s
    d = _base_series(cap)
    s, one, u, q, A, P = d['s'], d['one'], d['u'], d['q'], d['A'], d['P']
    a, b, c, beta, gamma = d['a'], d['b'], d['c'], d['beta'], d['gamma']
    co = P.log().coeffs()
    assert co[0] == 0
    logP_over_s = fmpq_series(co[1:])        # exact through s^(cap-2)
    mlogP = (one - 2 * s) * logP_over_s * Q(1, 2)          # m log P
    assert mlogP.coeffs()[0] == 1
    E = (mlogP - 1).exp()                    # P^m / e
    E1 = beta
    E2 = gamma + (beta * beta - beta * b) * Q(1, 2)
    E3 = (beta - b) * gamma + beta * (beta - b) * (beta - 2 * b) * Q(1, 6)
    E4 = (gamma * (gamma - c) * Q(1, 2)
          + gamma * (beta - b) * (beta - 2 * b) * Q(1, 2)
          + beta * (beta - b) * (beta - 2 * b) * (beta - 3 * b) * Q(1, 24))
    R2 = 2 * (E2 + a * E1)
    R3 = 6 * (E3 + a * E2)
    R4 = 24 * (E4 + a * E3)
    L = q.log()
    corr = one - L * R2 * Q(1, 2) + L * L * (R4 + 4 * R3 + 2 * R2) * Q(1, 8)
    f = A * E * corr * (u * q).inv()         # s/(W q) = 1/(u q)
    co = f.coeffs()
    co = list(co) + [Q(0)] * (cap - len(co))
    return [Q(x) for x in co[:N]]


def series_D(N):
    """Exact Taylor coefficients d_0..d_{N-1} of D(s) = W q^(-mu) - (q-1)."""
    cap = N + 2
    d = _base_series(cap)
    mu = d['a'] + d['beta']
    L = d['q'].log()
    D = d['W'] * (-(mu * L)).exp() - (d['q'] - 1)
    co = D.coeffs()
    co = list(co) + [Q(0)] * (cap - len(co))
    return [Q(x) for x in co[:N]]


# ----------------------------------------------------------------------------
# ball arithmetic (arb for real s, acb for complex s); s must not contain 0
# ----------------------------------------------------------------------------
def base_ball(s):
    u = 1 + s * Q(9, 2)
    W = s * u
    q = 1 + s * (1 + s * (Q(7, 2) - 10 * s))
    m = 1 / (2 * s) - 1
    A = 1 + q * W
    P = 1 + W * (2 + q * W)
    return u, W, q, m, A, P


def f_ball(s):
    """Enclosure of f(s) for a real (arb) or complex (acb) ball s, 0 not in s.
    Follows the definition with m = 1/(2s) - 1 literally."""
    u, W, q, m, A, P = base_ball(s)
    a = q * W / A
    b = 2 * W * A / P
    c = q * W * W / P
    m1 = m * (m - 1)
    m2 = m1 * (m - 2)
    m3 = m2 * (m - 3)
    E1 = m * b
    E2 = m * c + m1 * b * b / 2
    E3 = m1 * b * c + m2 * b * b * b / 6
    E4 = m1 * c * c / 2 + m2 * b * b * c / 2 + m3 * b * b * b * b / 24
    R2 = 2 * (E2 + a * E1)
    R3 = 6 * (E3 + a * E2)
    R4 = 24 * (E4 + a * E3)
    L = q.log()
    corr = 1 - L * R2 / 2 + L * L * (R4 + 4 * R3 + 2 * R2) / 8
    G = A * (m * P.log()).exp()
    e = arb.const_e()
    return G * corr / (u * q * e)            # (s/e) G corr/(W q), s/W = 1/u


def D_ball(s):
    """Enclosure of D(s) = W q^(-mu) - (q - 1) for a ball s, 0 not in s."""
    u, W, q, m, A, P = base_ball(s)
    mu = q * W / A + m * 2 * W * A / P
    return W * (-(mu * q.log())).exp() - (q - 1)


def T2_ball(z):
    return T2[0] + z * (T2[1] + z * T2[2])


# ----------------------------------------------------------------------------
# exact helpers
# ----------------------------------------------------------------------------
def fl(x):
    """float value of an fmpq (for printing only; safe for huge numerators)."""
    return int(x.p) / int(x.q)


def arb_to_fmpq_exact(x):
    """Exact rational value of an exact arb (radius 0), e.g. x.upper()."""
    assert x.is_exact()
    man, ex = x.man_exp()
    return Q(man) * Q(2) ** int(ex)


def upper_q(x):
    """Rational upper bound for a real ball."""
    return arb_to_fmpq_exact(x.upper())


def lower_q(x):
    return arb_to_fmpq_exact(x.lower())


def analyticity_margins(rho):
    """Exact triangle-inequality bounds on the closed disc |s| <= rho:
    returns (|q-1|, |qW|, |2W+qW^2|, |9s/2|) upper bounds.  If all four are < 1
    then q, 1+qW, P = 1+2W+qW^2 lie in {|w-1| < 1} (no zero, principal log
    analytic) and 1 + 9s/2 != 0 on the closed disc."""
    rho = Q(rho)
    wbar = rho + Q(9, 2) * rho ** 2
    qbar = rho + Q(7, 2) * rho ** 2 + 10 * rho ** 3
    return (qbar, (1 + qbar) * wbar, 2 * wbar + (1 + qbar) * wbar ** 2,
            Q(9, 2) * rho)


def poly_coeffs_G(d):
    """Exact coefficients c_j = [z^j](1+qz)(1+2z+qz^2)^(d-1) at s = 1/(2d)."""
    s = Q(1, 2 * d)
    W = s + Q(9, 2) * s ** 2
    q = 1 + s + Q(7, 2) * s ** 2 - 10 * s ** 3
    p = fmpq_poly([1, q]) * fmpq_poly([1, 2, q]) ** (d - 1)
    c = [Q(x) for x in p.coeffs()]
    assert len(c) == 2 * d
    return s, W, q, c


def F_exact(d):
    """F_d = sum_j c_j W^j q^(-binom(j,2)) as an exact rational; also G(W)."""
    s, W, q, c = poly_coeffs_G(d)
    qinv = 1 / q
    F = Q(0)
    G = Q(0)
    Wj = Q(1)          # W^j
    qj = Q(1)          # q^(-binom(j,2)); binom(j+1,2) - binom(j,2) = j
    qpow = Q(1)        # q^(-j)
    for j, cj in enumerate(c):
        F += cj * Wj * qj
        G += cj * Wj
        Wj *= W
        qj *= qpow
        qpow *= qinv
    return s, W, q, c, F, G
