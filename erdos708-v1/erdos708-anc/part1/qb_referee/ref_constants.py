"""Referee (2026-12-04): independent re-derivation of the Lemma C3 / Lemma 4.5 constants of
the paper. Own code; sympy + Fraction only."""
import sympy as sp
from fractions import Fraction as F

lam, eta = sp.symbols('lam eta', positive=True)
# Case II: n = 1/eta^2, p = lam/eta, theta = 1/p + (1+1/p)*eta
n = 1/eta**2; p = lam/eta
th = 1/p + (1 + 1/p)*eta
print("theta simplifies to eta(1+lam+eta)/lam:", sp.simplify(th - eta*(1+lam+eta)/lam) == 0)
# n h(th) >= 1  <=>  4 n^2 th(1-th)/p >= (1 + n th)^2   (both sides >= 0)
lhs = 4*n**2*th*(1-th)/p; rhs = (1+n*th)**2
K_note = (lam+1+eta)*(3-lam-5*eta) - 4*eta*(1+eta)*(1+(1+eta)/lam) - lam*(2*eta*(lam+1+eta)+lam*eta**2)
ratio = sp.simplify((lhs-rhs)*eta**2*lam**2 - K_note)  # expect 0: (lhs-rhs) = K/(eta^2 lam^2)
print("(lhs-rhs)*eta^2*lam^2 - K =", ratio)
print("K(7/4,1/9) =", sp.nsimplify(K_note.subs({lam: sp.Rational(7,4), eta: sp.Rational(1,9)})))
k3 = sp.expand(sp.simplify(K_note.subs(lam, 3*eta)))
print("K(3eta,eta) =", k3)
print("K(3/9,1/9) =", k3.subs(eta, sp.Rational(1,9)))
print("d2K/dlam2 =", sp.simplify(sp.diff(K_note, lam, 2)))
print("dK/deta =", sp.simplify(sp.diff(K_note, eta)))
# Case I at lam=7/4, sqrt n = 9
L = F(7,4); print("Case I:", 9*(L-1/L-1) - 1/L - 1)
# Case 2a constants
s3 = sp.sqrt(3)
th_ = sp.Symbol('t')
c0 = 1/s3; kap = 1/s3 + 1 - s3/2
print("2a: R coef =", sp.nsimplify(c0 - kap/2), float(c0-kap/2), " sqrt(n) coef =", sp.nsimplify(sp.Rational(3,2)*kap), float(sp.Rational(3,2)*kap))
for N in (32, 81):
    print(" 2a value at n=R=%d:" % N, float((c0-kap/2)*N - sp.Rational(3,2)*kap*sp.sqrt(N) - 1))
# Case 2b at n=R=81
t = sp.Rational(1,3) + sp.Rational(4,3)/9
h2 = sp.sqrt(2*t*(1-t)) - t
print("2b theta=", t, " 81*h2-1 =", float(81*h2-1))
