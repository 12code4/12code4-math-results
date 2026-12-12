#!/usr/bin/env python3
"""Own exact check of the n = 81 constants of Lemma C3 (note Section 5), with sympy (exact rationals / polynomials)."""
import sympy as sp
lam, eta, th = sp.symbols('lambda eta theta', positive=True)
s = 1 + lam + eta
K = (lam + 1 + eta) * (3 - lam - 5 * eta) - 4 * eta * (1 + eta) * (1 + (1 + eta) / lam) \
    - lam * (2 * eta * (lam + 1 + eta) + lam * eta ** 2)
# derivation of K from n*h(theta) >= 1, n = 1/eta^2, p = lam/eta, theta = 1/p + (1+1/p)*eta
n = 1 / eta ** 2; p = lam / eta
thb = 1 / p + (1 + 1 / p) * eta
print("theta_bar == eta*s/lam:", sp.simplify(thb - eta * s / lam) == 0)
# squared form: 4 n^2 th(1-th)/p - (1 + n th)^2 >= 0 ; multiply by eta^2*lam^2 (positive)
sq = sp.together((4 * n ** 2 * thb * (1 - thb) / p - (1 + n * thb) ** 2) * eta ** 2 * lam ** 2)
print("squared form * eta^2 lam^2 == K:", sp.simplify(sq - K) == 0)
Kp = 4 * s * (lam - eta * s) - lam * (s + eta * lam) ** 2
print("K == K'/lam with K' = 4s(lam - eta s) - lam (s + eta lam)^2:", sp.simplify(K - Kp / lam) == 0)
v = K.subs({lam: sp.Rational(7, 4), eta: sp.Rational(1, 9)})
print("K(7/4, 1/9) =", sp.nsimplify(v), "=", float(v), "(claimed 593/20412):", v == sp.Rational(593, 20412))
K3 = sp.expand(K.subs(lam, 3 * eta))
claimed = sp.Rational(5, 3) - sp.Rational(8, 3) * eta - sp.Rational(130, 3) * eta ** 2 - 24 * eta ** 3 - 9 * eta ** 4
print("K(3eta, eta) =", K3, " equals claimed:", sp.simplify(K3 - claimed) == 0)
print("K(3eta,eta) at eta=1/9:", K3.subs(eta, sp.Rational(1, 9)), "(claimed bound 5256/6561); decreasing on eta>0: all coefficients after the constant are negative")
# concavity in lam: d2K/dlam2 for lam > 0
d2 = sp.simplify(sp.diff(K, lam, 2))
print("d2K/dlam2 =", sp.factor(d2))
# monotonicity in eta for fixed lam
dK = sp.expand(sp.diff(K * lam, eta))
print("d(lam*K)/deta =", sp.collect(dK, eta), "  (all coefficients negative for lam > 0?)",
      all(c.subs(lam, 1) < 0 for c in sp.Poly(dK, eta).coeffs()), sp.Poly(dK, eta, lam).coeffs())
# Case I margin
lv, rn = sp.Rational(7, 4), 9
print("Case I at lam=7/4, sqrt n = 9:", rn * (lv - 1 / lv - 1) - 1 / lv - 1, "(claimed 1/28)")
# Case 2a, 2b values at n = R = 81
r3 = sp.sqrt(3)
v2a = 81 * (1 / r3 - (sp.Rational(1, 2) + sp.Rational(3, 2) * sp.Rational(1, 9)) * (1 / r3 + 1 - r3 / 2)) - 1
print("Case 2a at n=R=81:", sp.N(v2a, 12), " coefficient forms:", sp.N(1 / r3 - (1 / r3 + 1 - r3 / 2) / 2, 12), sp.N(sp.Rational(3, 2) * (1 / r3 + 1 - r3 / 2), 12))
for nn in (31, 32):
    print(f"  2a at R=n={nn}:", sp.N(nn * (1 / r3 - (sp.Rational(1, 2) + sp.Rational(3, 2) / sp.sqrt(nn)) * (1 / r3 + 1 - r3 / 2)) - 1, 10))
t = sp.Rational(13, 27)
v2b = 81 * (sp.sqrt(2 * t * (1 - t)) - t) - 1
print("Case 2b at n=R=81, theta=13/27:", sp.N(v2b, 12))
# Case II: also scan K on a fine grid of lam in [3eta, 7/4] at eta = 1/9 and at eta = 1/9 small values, exact
grid = [sp.Rational(1, 3) + sp.Rational(k, 400) * (sp.Rational(7, 4) - sp.Rational(1, 3)) for k in range(401)]
mn = min(K.subs({eta: sp.Rational(1, 9), lam: g}) for g in grid)
print("min of K(lam, 1/9) on 401-point grid of [1/3, 7/4]:", mn, float(mn))
# and, directly, for n = 81 every prime 3 <= p < 81: II or I bound >= 0 (exact, sqrt n = 9 rational)
bad = []
for pp in sp.primerange(3, 81):
    thp = sp.Rational(1, pp) + (1 + sp.Rational(1, pp)) * sp.Rational(1, 9)
    I = pp - thp * 81 - 1
    IIsq_ok = (4 * 81 ** 2 * thp * (1 - thp) / pp - (1 + 81 * thp) ** 2) >= 0 and 1 - 2*thp > -10  # squared II
    if not (I >= 0 or IIsq_ok):
        bad.append(pp)
print("n=81 primes 3<=p<81 with neither Case II nor Case I bound >= 0:", bad)
