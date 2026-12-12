"""Fresh referee: symbolic checks of Section 'All dimensions' from the paper text.
(1) Lemma C: E(s) >= 0 on (0,1/4] (Sturm via sympy count_roots).
(2) Taylor coefficients of f.
(3) Exact F_d(W,q)/(Wq) for d=2..12 -> K_d; compare with 53/24+15/(2d)."""
import sympy as sp
from fractions import Fraction as Fr
s = sp.symbols('s', positive=True)
W = s + sp.Rational(9,2)*s**2
q = 1 + s + sp.Rational(7,2)*s**2 - 10*s**3
m = 1/(2*s) - 1
Q = 1 + 2*W + q*W**2
mu = q*W/(1+q*W) + m*2*W*(1+q*W)/Q
t = q - 1
rho = W/(q-1) - 1
print("rho simplifies to", sp.factor(sp.simplify(rho)))
E = rho - rho**2/2 + rho**3/3 - rho**4/4 - mu*(t - t**2/2 + t**3/3)
E = sp.together(sp.cancel(E))
num, den = sp.fraction(E)
num = sp.Poly(sp.expand(num), s); den = sp.Poly(sp.expand(den), s)
# strip powers of s
k = 0
while num.eval(0) == 0:
    num = sp.Poly(sp.cancel(num.as_expr()/s), s); k += 1
kd = 0
while den.eval(0) == 0:
    den = sp.Poly(sp.cancel(den.as_expr()/s), s); kd += 1
print(f"E = s^{k-kd} * n(s)/D(s); deg n = {num.degree()}, n(0) = {num.eval(0)}, deg D = {den.degree()}, D(0)={den.eval(0)}")
g = sp.gcd(num.as_expr(), den.as_expr()); print("gcd(n,D) =", g)
print("roots of n in [0,1/4]:", num.count_roots(0, sp.Rational(1,4)), " roots of D in [0,1/4]:", den.count_roots(0, sp.Rational(1,4)))
print("sign n(1/4), D(1/4):", sp.sign(num.eval(sp.Rational(1,4))), sp.sign(den.eval(sp.Rational(1,4))))
# tightness claim
ser = sp.series(W*q**(-mu) - (q-1), s, 0, 6).removeO()
print("W q^-mu - (q-1) =", sp.expand(ser))

# (2) Taylor of f
L = sp.log(q)
y = q*W/(1+q*W); pi1 = (2*W + 2*q*W**2)/Q; pi2 = 2*q*W**2/Q
D1 = y + m*pi1; D2 = -y**2 + m*(pi2 - pi1**2)
D3 = 2*y**3 + m*(2*pi1**3 - 3*pi1*pi2); D4 = -6*y**4 + m*(12*pi1**2*pi2 - 3*pi2**2 - 6*pi1**4)
R2 = D2 + D1**2; R3 = D3 + 3*D1*D2 + D1**3; R4 = D4 + 4*D1*D3 + 3*D2**2 + 6*D1**2*D2 + D1**4
corr = 1 - L/2*R2 + L**2/8*(R4 + 4*R3 + 2*R2)
f = sp.exp(sp.log(1+q*W) + m*sp.log(Q) - 1)*corr/(q*(1+sp.Rational(9,2)*s))
fs = sp.series(f, s, 0, 5).removeO()
print("f series:", [sp.nsimplify(fs.coeff(s, i)) for i in range(5)])
