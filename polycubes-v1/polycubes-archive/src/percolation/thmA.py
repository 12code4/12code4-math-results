"""Theorem A (site percolation on Z^d, all d >= 2), computer-assisted parts.

Phi(p,q,d) = p q^(2d-2) * alpha * u* * mu/(1+mu), where
  eps = p(1-1/q), a = 1-eps, c1 = 2/(eps(2-eps)), alpha = q-1+c1,
  mu = ln(1/a)/ln q, u* = (alpha/(c1(1+mu)))^(1/mu).
Claim: Phi(p_d, q_d, d) < 1 with p_d = 1/(2d - 5/2 + C/d), q_d = 1 + s + beta s^2, s = 1/(2d).
See notes/site-percolation.md for the proof that Phi < 1 implies p_c^site(Z^d) >= p_d.

Usage:
  python3 thmA.py perd C beta d0 d1        # ball arithmetic, every d in [d0, d1]
  python3 thmA.py series C beta            # exact Taylor coefficients of Phi(s) to s^3 (sympy)
  python3 thmA.py circle C beta R narcs    # max over |s| = R of |Phi - T2| / R^3 (ball arithmetic)
  python3 thmA.py tail C beta R narcs d0   # all of the above for d >= d0 (needs series + circle)
"""
import sys
from flint import arb, acb, fmpq, ctx

ctx.prec = 256

def phi_parts(s, C, beta, one):
    # works for arb or acb s; C, beta fmpq
    q = one + s + beta * s * s
    p = s / (one - fmpq(5, 2) * s + 2 * C * s * s)
    eps = p * (q - one) / q
    a = one - eps
    c1 = 2 / (eps * (2 - eps))
    alpha = q - one + c1
    lq = q.log()
    mu = -(a.log()) / lq
    L = (alpha / (c1 * (one + mu))).log()
    # p q^(1/s - 2) alpha mu/(1+mu) exp(L/mu)
    return p * ((one / s - 2) * lq).exp() * alpha * mu / (one + mu) * (L / mu).exp()

def phi_real(d, C, beta):
    s = arb(fmpq(1, 2 * d))
    return phi_parts(s, C, beta, arb(1))

def perd(C, beta, d0, d1, verbose=True):
    worst = None
    for d in range(d0, d1 + 1):
        v = phi_real(d, C, beta)
        if not (v < 1):
            print("FAIL at d =", d, v)
            return False
        m = (1 - v).lower() * (2 * d) ** 2   # margin in units of s^2
        if worst is None or m < worst[1]:
            worst = (d, m)
        if verbose and (d <= 12 or d in (20, 50, 100, 1000) or d == d1):
            print(f"d={d}: Phi = {v.mid().str(12)} +/- {v.rad().str(3)}  (1-Phi)/s^2 >= {m.str(6)}")
    print(f"perd OK for d in [{d0},{d1}]; smallest (1-Phi)/s^2 = {worst[1].str(6)} at d={worst[0]}")
    return True

def series(C, beta, order=4):
    import sympy as sp
    s = sp.symbols('s', positive=True)
    Cs, bs = sp.Rational(C.p, C.q), sp.Rational(beta.p, beta.q)
    q = 1 + s + bs * s**2
    p = s / (1 - sp.Rational(5, 2) * s + 2 * Cs * s**2)
    eps = sp.simplify(p * (q - 1) / q)
    a = 1 - eps
    c1 = 2 / (eps * (2 - eps))
    alpha = q - 1 + c1
    mu = -sp.log(a) / sp.log(q)
    L = sp.log(1 + (q - 1) / c1) - sp.log(1 + mu)
    # log Phi = log p + (1/s-2) log q + log(alpha*mu) - log(1+mu) + L/mu
    # alpha*mu*p is analytic; write alpha*eps finite: alpha*mu = (alpha*eps)*(mu/eps)
    expr = sp.log(p / s) + (1 / s - 2) * sp.log(q) + sp.log(sp.expand(alpha * eps)) \
        + sp.log(mu * s / eps) - sp.log(1 + mu) + L / mu
    ser = sp.series(expr, s, 0, order).removeO()
    Phi = sp.series(sp.exp(ser), s, 0, order).removeO()
    coeffs = [sp.nsimplify(sp.expand(Phi).coeff(s, k)) for k in range(order)]
    return coeffs

def circle(C, beta, R, narcs, T):
    # max over |s| = R of |Phi(s) - T(s)| / R^3, T = Taylor polynomial (list of fmpq)
    import math
    one = acb(1)
    Rr = arb(R)
    best = arb(0)
    pi = arb.pi()
    for j in range(narcs):
        # arc of angles [2 pi j/n, 2 pi (j+1)/n]; enclose by the ball around the midpoint chord
        th = (2 * j + 1) * pi / narcs
        half = pi / narcs
        mid = acb(Rr * th.cos(), Rr * th.sin())
        # the arc lies within distance R*half of mid (chord bound |e^{ix}-1| <= |x|)
        rad = (Rr * half).upper()
        sball = acb(arb(mid.real.mid(), rad + mid.real.rad()), arb(mid.imag.mid(), rad + mid.imag.rad()))
        v = phi_parts(sball, C, beta, one)
        t = acb(0)
        for k in reversed(range(len(T))):
            t = t * sball + acb(T[k])
        g = abs(v - t) / (Rr ** 3)
        if not g.is_finite():
            print("non-finite enclosure on arc", j)
            return None
        u = arb(g.upper())
        if u > best:
            best = u
    return best

if __name__ == "__main__":
    cmd = sys.argv[1]
    C = fmpq(*map(int, sys.argv[2].split('/'))) if '/' in sys.argv[2] else fmpq(int(sys.argv[2]))
    beta = fmpq(*map(int, sys.argv[3].split('/'))) if '/' in sys.argv[3] else fmpq(int(sys.argv[3]))
    if cmd == "perd":
        perd(C, beta, int(sys.argv[4]), int(sys.argv[5]))
    elif cmd == "series":
        print(series(C, beta))
