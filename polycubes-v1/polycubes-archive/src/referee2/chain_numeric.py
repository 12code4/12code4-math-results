"""Referee 2: independent numerical pass over Steps 3-6 (written from the statements only).

  A. exact F_d/(Wq) for d = 2..12 (Fractions), K_d := (F_d/(Wq) - (2d-3)e) * 2d/e, against 3 and 53/24 + 15/(2d)
  B. Lemma C's condition W q^(-mu) >= q - 1 at s = 1/(2d), d = 2..DMAX (arb balls, certified comparisons)
  C. direct F_d/(Wq) in arb for d = 13..D2 (no Lemma T, no circle bound) against Theorem 2's bound,
     and Lemma T's majorant 2de f(1/(2d)) >= F_d/(Wq)
  D. Taylor coefficients of f by sympy (exact)
  E. rigorous circle bound M3 := max_{|z|=1/26} |f(z) - 1 + 3z - 53/24 z^2| 26^3 by acb balls over arcs
usage: python3 chain_numeric.py [A B C D E] ; DMAX, D2, ARCS via env
"""
import os, sys
from fractions import Fraction as Fr
from math import comb
import flint
from flint import arb, acb, arb_poly

flint.ctx.prec = 256
E1 = arb(1).exp()


def F_exact(d):
    s = Fr(1, 2 * d); W = s + Fr(9, 2) * s * s; q = 1 + s + Fr(7, 2) * s * s - 10 * s ** 3
    G = [Fr(1), q]; P = [Fr(1), Fr(2), q]
    for _ in range(d - 1):
        G = [sum(G[i] * P[j - i] for i in range(max(0, j - 2), min(j, len(G) - 1) + 1)) for j in range(len(G) + 2)]
    return W, q, sum(c * W ** j / q ** comb(j, 2) for j, c in enumerate(G))


def part_A():
    print("A. exact F_d/(Wq), K_d = (F_d/(Wq) - (2d-3)e) 2d/e")
    for d in range(2, 13):
        W, q, F = F_exact(d)
        lam = F / (W * q)
        K = (arb(lam.numerator) / lam.denominator - (2 * d - 3) * E1) * 2 * d / E1
        t2 = Fr(53, 24) + Fr(15, 2 * d)
        ok1 = K < 3; ok2 = K < arb(t2.numerator) / t2.denominator
        print(f"  d={d:2d}  F/(Wq)={float(lam):.6f}  K={K.mid().str(8)}  K<3:{ok1}  K<53/24+15/(2d) [{float(t2):.4f}]:{ok2}")


def wq(d):
    s = arb(1) / (2 * d)
    W = s + arb(9) / 2 * s * s
    q = 1 + s + arb(7) / 2 * s * s - 10 * s ** 3
    return s, W, q


def part_B(DMAX):
    bad = 0; minrel = None
    for d in range(2, DMAX + 1):
        s, W, q = wq(d)
        mu = q * W / (1 + q * W) + (d - 1) * 2 * W * (1 + q * W) / (1 + 2 * W + q * W * W)
        lhs = W * (-(mu * q.log())).exp()
        diff = lhs - (q - 1)
        if not diff > 0:
            bad += 1; print("  B fails or undecided at d =", d, diff)
        rel = diff / s ** 3                     # should tend to 1/2
        if d in (2, 3, 13, 100, 10 ** 4, DMAX):
            print(f"  d={d}: (Wq^-mu - (q-1))/s^3 = {rel.mid().str(8)}")
    print(f"B. Lemma C condition at s = 1/(2d), d = 2..{DMAX}: {bad} failures/undecided")


def F_arb(d):
    s, W, q = wq(d)
    G = arb_poly([1, q]) * arb_poly([1, 2, q]) ** (d - 1)
    L = q.log()
    tot = arb(0)
    for j in range(2 * d):
        tot += G[j] * W ** j * (-(L * comb(j, 2))).exp()
    return s, W, q, tot


def f_formula(s, m=None):
    """f(s) of Step 5, for arb or acb s; m defaults to 1/(2s) - 1."""
    W = s + 9 * s * s / 2
    q = 1 + s + 7 * s * s / 2 - 10 * s ** 3
    if m is None:
        m = 1 / (2 * s) - 1
    L = q.log()
    x = q * W / (1 + q * W)
    P = 1 + 2 * W + q * W * W
    p1 = (2 * W + 2 * q * W * W) / P
    p2 = 2 * q * W * W / P
    D1 = x + m * p1
    D2 = -x ** 2 + m * (p2 - p1 ** 2)
    D3 = 2 * x ** 3 + m * (2 * p1 ** 3 - 3 * p1 * p2)
    D4 = -6 * x ** 4 + m * (12 * p1 ** 2 * p2 - 3 * p2 ** 2 - 6 * p1 ** 4)
    R2 = D2 + D1 ** 2
    R3 = D3 + 3 * D1 * D2 + D1 ** 3
    R4 = D4 + 4 * D1 * D3 + 3 * D2 ** 2 + 6 * D1 ** 2 * D2 + D1 ** 4
    corr = 1 - L / 2 * R2 + L * L / 8 * (R4 + 4 * R3 + 2 * R2)
    return ((1 + q * W).log() + m * P.log() - 1).exp() * corr / (q * (1 + 9 * s / 2))


def part_C(D2):
    bad = 0; badT = 0; worst = None
    for d in list(range(13, 200)) + list(range(200, D2 + 1, 37)):
        s, W, q, F = F_arb(d)
        lam = F / (W * q)
        thm2 = (2 * d - 3) * E1 + 53 * E1 / (48 * d) + 15 * E1 / (4 * d * d)
        if not lam < thm2:
            bad += 1; print("  C: Theorem 2 not certified at d =", d)
        fb = 2 * d * E1 * f_formula(s)
        if not fb >= lam:
            badT += 1; print("  C: Lemma T majorant below F_d/(Wq) at d =", d, fb, lam)
        K = (lam - (2 * d - 3) * E1) * 2 * d / E1
        if d in (13, 50, 199, 200 + 37 * 20) or d + 37 > D2:
            print(f"  d={d}: K_d(direct) = {K.mid().str(8)}  vs 53/24+15/(2d) = {53/24 + 15/(2*d):.6f}")
    print(f"C. direct F_d/(Wq), d = 13..{D2} (sparse above 200): Thm2 failures {bad}, Lemma T failures {badT}")


def part_D():
    import sympy as sp
    s = sp.symbols('s')
    W = s + sp.Rational(9, 2) * s ** 2
    q = 1 + s + sp.Rational(7, 2) * s ** 2 - 10 * s ** 3
    # f as in Step 5, with m = 1/(2s) - 1, via the same cumulant formulas but symbolic
    expr = f_formula_sym(s, W, q, sp)
    ser = sp.series(expr, s, 0, 6).removeO()
    print("D. Taylor coefficients of f:", [sp.nsimplify(ser.coeff(s, k)) for k in range(6)])


def f_formula_sym(s, W, q, sp):
    m = 1 / (2 * s) - 1
    L = sp.log(q)
    x = q * W / (1 + q * W); P = 1 + 2 * W + q * W ** 2
    p1 = (2 * W + 2 * q * W ** 2) / P; p2 = 2 * q * W ** 2 / P
    D1 = x + m * p1; D2 = -x ** 2 + m * (p2 - p1 ** 2)
    D3 = 2 * x ** 3 + m * (2 * p1 ** 3 - 3 * p1 * p2)
    D4 = -6 * x ** 4 + m * (12 * p1 ** 2 * p2 - 3 * p2 ** 2 - 6 * p1 ** 4)
    R2 = D2 + D1 ** 2; R3 = D3 + 3 * D1 * D2 + D1 ** 3
    R4 = D4 + 4 * D1 * D3 + 3 * D2 ** 2 + 6 * D1 ** 2 * D2 + D1 ** 4
    corr = 1 - L / 2 * R2 + L ** 2 / 8 * (R4 + 4 * R3 + 2 * R2)
    return sp.exp(sp.log(1 + q * W) + m * sp.log(P) - 1) * corr / (q * (1 + sp.Rational(9, 2) * s))


def part_E(ARCS):
    """Rigorous upper bound for M3 = max_{|z|=1/26} |g(z)|/|z|^3, g = f - 1 + 3z - 53/24 z^2.
    Split the circle into ARCS arcs; each arc lies in the box Z_k = centre zc_k +- rho (rho >= half the
    arc length). With h(z) = g(z)/z^3 (analytic on the box), |h(z)| <= |h(zc)| + |z - zc| sup_{Z_k} |h'|
    (mean value along the segment [zc, z], which lies in the convex box); sup |h'| is an acb enclosure of
    h' over the whole box via acb_series of length 2. Lower bound: max |h(zc)|."""
    from flint import acb_series
    flint.ctx.prec = 128
    r = arb(1) / 26
    pi = arb.pi()
    rho = (r * pi / ARCS) * arb("1.0001")
    up_worst = arb(0); lo = arb(0)

    def h_ser(Z):
        z = acb_series([Z, 1], prec=2)
        g = f_formula(z) - 1 + 3 * z - z * z * acb(53) / 24
        return g / (z * z * z)

    for k in range(ARCS):
        th = (2 * k + 1) * pi / ARCS
        zc = acb(r * th.cos(), r * th.sin())
        hc = h_ser(zc).coeffs()[0]
        Z = acb(arb(zc.real.mid(), rho.upper() + abs(zc.real.rad())), arb(zc.imag.mid(), rho.upper() + abs(zc.imag.rad())))
        dh = h_ser(Z).coeffs()[1]
        ub = abs(hc) + rho * 2 ** 0.5 * abs(dh)      # |z - zc| <= rho*sqrt(2) in the box
        if ub.upper() > up_worst.upper():
            up_worst = arb(ub.upper())
        if abs(hc).lower() > lo.lower():
            lo = arb(abs(hc).lower())
    print(f"E. circle |z|=1/26, {ARCS} arcs: M3 >= {lo.mid().str(10)},  M3 <= {up_worst.mid().str(10)};  certified M3 <= 15: {up_worst < 15}")


if __name__ == '__main__':
    parts = sys.argv[1:] or list('ABCDE')
    if 'A' in parts: part_A()
    if 'B' in parts: part_B(int(os.environ.get('DMAX', 200000)))
    if 'C' in parts: part_C(int(os.environ.get('D2', 3000)))
    if 'D' in parts: part_D()
    if 'E' in parts: part_E(int(os.environ.get('ARCS', 20000)))
