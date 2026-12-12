"""Referee's independent check of polycubes Theorem A (site percolation), 2026-12-08.
Written from the formulas in notes/site-percolation.md §2.4 (eq. (3)) only.

Phi(p,q,d) = p q^(2d-2) alpha mu/(1+mu) * (alpha/(c1 (1+mu)))^(1/mu)
eps = p(1-1/q), a = 1-eps, c1 = 2/(eps(2-eps)), alpha = q-1+c1, mu = ln(1/a)/ln q.
p_d = 1/(2d - 5/2 + C/d), q_d = 1 + s + beta s^2, s = 1/(2d).
"""
import sys
import mpmath as mp
import sympy as sp
from fractions import Fraction

def phi_mp(d, C, beta):
    s = mp.mpf(1) / (2*d)
    p = 1 / (2*d - mp.mpf(5)/2 + mp.mpf(C.numerator)/C.denominator/d)
    q = 1 + s + mp.mpf(beta.numerator)/beta.denominator*s*s
    eps = p*(1 - 1/q); a = 1 - eps
    c1 = 2/(eps*(2 - eps)); alpha = q - 1 + c1
    mu = mp.log(1/a)/mp.log(q)
    ustar = mp.exp((mp.log1p((q-1)/c1) - mp.log1p(mu))/mu)
    return p * q**(2*d-2) * alpha * mu/(1+mu) * ustar

def series_sym(C, beta, order=4):
    s = sp.symbols('s', positive=True)
    C = sp.Rational(C); beta = sp.Rational(beta)
    p = s/(1 - sp.Rational(5,2)*s + 2*C*s**2)
    q = 1 + s + beta*s**2
    eps = p*(1 - 1/q)
    c1 = 2/(eps*(2-eps)); alpha = q - 1 + c1
    mu = -sp.log(1-eps)/sp.log(q)
    # log Phi = log p + (1/s - 2) log q + log alpha + log mu - log(1+mu) + (log(1+(q-1)/c1) - log(1+mu))/mu
    logphi = sp.log(p/s) + sp.log(s) + (1/s - 2)*sp.log(q) + sp.log(alpha*eps) - sp.log(eps) \
             + sp.log(mu) - sp.log(1+mu) + (sp.log(1 + (q-1)/c1) - sp.log(1+mu))/mu
    # combine the singular logs: log s + log(alpha eps)/... handled numerically below; use series of Phi directly
    phi = (p*sp.exp((1/s-2)*sp.log(q))*alpha*mu/(1+mu)*sp.exp((sp.log(1+(q-1)/c1) - sp.log(1+mu))/mu))
    ser = sp.series(phi, s, 0, order).removeO()
    return [sp.nsimplify(sp.simplify(ser.coeff(s, k))) for k in range(order)]

if __name__ == "__main__":
    mp.mp.dps = 60
    for C, beta in ((Fraction(9,5), Fraction(2)), (Fraction(6,5), Fraction(5,2))):
        print("C =", C, "beta =", beta)
        co = series_sym(C, beta)
        print("  sympy series coefficients:", co)
        Phi2 = Fraction(65,12) - Fraction(5,2)*beta + beta**2/2 - 2*C
        print("  claimed general Phi2 formula gives", Phi2)
        # high-precision numeric limit (1-Phi)/s^2
        for d in (10**4, 10**6, 10**8):
            s = mp.mpf(1)/(2*d)
            print("  d=%g  (1-Phi)/s^2 = %s" % (d, mp.nstr((1-phi_mp(d, C, beta))/s**2, 12)))
        bad = [d for d in range(2, 20001) if phi_mp(d, C, beta) >= 1]
        print("  d in [2,20000] with Phi >= 1:", bad[:40], "... count", len(bad))
