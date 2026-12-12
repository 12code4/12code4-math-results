"""Audit: small side checks (tightness series of Lemma C, six-term remark, Lemma A constants)."""
import sympy as sp
from flint import arb, acb, ctx
import importlib.util, sys
ctx.prec = 200
s = sp.symbols('s')
W = s + sp.Rational(9, 2) * s**2; q = 1 + s + sp.Rational(7, 2) * s**2 - 10 * s**3
m = 1 / (2 * s) - 1
mu = q * W / (1 + q * W) + m * 2 * W * (1 + q * W) / (1 + 2 * W + q * W**2)
print("[tight] W q^-mu - (q-1) =", sp.series(W * sp.exp(-mu * sp.log(q)) - (q - 1), s, 0, 5))
# Lemma A constants on |s| = 1/26 (worst case is |s| maximal, all coefficients bounded by abs values)
r = sp.Rational(1, 26)
print("[A] |W|<=", float(r + sp.Rational(9, 2) * r**2), " |q-1|<=", float(r + sp.Rational(7, 2) * r**2 + 10 * r**3),
      " |qW|<=", float((1 + r + sp.Rational(7, 2) * r**2 + 10 * r**3) * (r + sp.Rational(9, 2) * r**2)),
      " |Q-1|<=", float(2 * (r + sp.Rational(9, 2) * r**2) + (1 + r + sp.Rational(7, 2) * r**2 + 10 * r**3) * (r + sp.Rational(9, 2) * r**2)**2))
# six-term remark: K(s) = (f(s)-1+3s)/s^2 <= 53/24 + c3 s + c4 s^2 + c5 s^3 + M6 s^4 on |s|<=1/20
spec = importlib.util.spec_from_file_location('u', __file__.replace('misc_checks.py', 'uniform_check.py'))
sys.argv = ['uniform_check.py', 'R0']
u = importlib.util.module_from_spec(spec); spec.loader.exec_module(u)
exec(open(__file__.replace('misc_checks.py', 'uniform_check.py')).read().split("if 'R' in parts:\n    from mpmath")[0].split("if 'R' in parts or 'M' in parts:")[1].replace('\n    ', '\n'), globals())
c = [1, -3, sp.Rational(53, 24), sp.Rational(189, 16), sp.Rational(162263, 1440), sp.Rational(-23385, 16)]
import math
R6 = arb(1) / 20; best = 0
for k in range(4000):
    th = arb(k) * arb.pi() / 4000
    z = acb(R6 * th.cos(), R6 * th.sin())
    val = fval(z)
    p = sum(acb(float(cc)) * z ** i for i, cc in enumerate(c))
    v = float(abs(val - p).mid()) * 20 ** 6
    best = max(best, v)
print(f"[six-term] point max of 20^6 |f - T5| on |z|=1/20 (4000 pts, not rigorous): {best:.2f}")
Ks = []
for i in range(1, 2001):
    sv = (i / 2000) / 20
    Kb = float(c[2]) + float(c[3]) * sv + float(c[4]) * sv**2 + float(c[5]) * sv**3 + best * sv**4
    Ks.append(Kb)
print(f"[six-term] implied sup_(0,1/20] K bound: {max(Ks):.4f}  (paper: 2.9371)")
