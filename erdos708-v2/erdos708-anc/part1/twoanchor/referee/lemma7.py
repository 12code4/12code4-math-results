import sympy as sp
from fractions import Fraction as Fr
lam, eta, c = sp.symbols('lam eta c', positive=True)
def K(l, e, cc):
    return (l+1+e)*(3-l-5*e) - 4*e*(1+e)*(1+(1+e)/l) - l*(2*cc*e*(l+1+e) + cc**2*l*e**2)
# identity: n h(theta) >= c  <=>  K_c >= 0 ; derive independently
p = lam/eta; n = 1/eta**2; th = 1/p + (1+1/p)*eta
# n h >= c  <=> 2 sqrt(th(1-th)/p) >= th + c/n  (theta + c eta^2 > 0) <=> 4 th(1-th)/p - (th + c eta^2)^2 >= 0
D = 4*th*(1-th)/p - (th + c*eta**2)**2
ratio = sp.simplify(D / K(lam, eta, c))
print("D/K_c =", ratio)
print("th simplifies to", sp.simplify(th - eta*(1+lam+eta)/lam))
K2 = K(lam, eta, 2)
print("K2(9/5,1/13) =", sp.nsimplify(K2.subs({lam: sp.Rational(9,5), eta: sp.Rational(1,13)})))
print("K2(3eta,eta) =", sp.expand(K2.subs(lam, 3*eta)))
print("K2(3/13,1/13) =", K2.subs({lam: sp.Rational(3,13), eta: sp.Rational(1,13)}))
print("d2K2/dlam2 =", sp.simplify(sp.diff(K2, lam, 2)))
print("dK2/deta =", sp.expand(sp.diff(K2, eta)))
# paper's c=1 values for sanity
K1 = K(lam, eta, 1)
print("K1(7/4,1/9)=", K1.subs({lam: sp.Rational(7,4), eta: sp.Rational(1,9)}), " K1(3eta,eta)=", sp.expand(K1.subs(lam,3*eta)), K1.subs({lam:sp.Rational(1,3),eta:sp.Rational(1,9)}))
# Case 2a: 0.22168 n - 1.06699 sqrt n - 2 >= 0 for n>=40 ; check constants enclosures
print("5sqrt3/12-1/2 =", sp.N(5*sp.sqrt(3)/12-sp.Rational(1,2), 12), " 3/2-sqrt3/4 =", sp.N(sp.Rational(3,2)-sp.sqrt(3)/4, 12))
import math
for nn in (39, 40):
    print(nn, 0.22168*nn - 1.06699*math.sqrt(nn) - 2)
# exact: at n=40, x=sqrt(40): need 0.22168*40 - 2 >= 1.06699*sqrt(40)
print("exact n=40:", (Fr(22168,100000)*40 - 2)**2 >= Fr(106699,100000)**2*40, (Fr(22168,100000)*40 - 2) > 0)
# Case 2b at n=169
t = Fr(1,3)+Fr(4,39); nn=169
print("2b: 2n^2 t(1-t) >= (2+n t)^2 :", 2*nn*nn*t*(1-t) >= (2+nn*t)**2, float(2*nn*nn*t*(1-t)), float((2+nn*t)**2), "t<=13/27", t <= Fr(13,27), "6t^2-6t+1<0", 6*t*t-6*t+1<0)
# Case I
l=Fr(9,5); s=13
print("Case I value:", s*(l-1/l-1) - 1/l - 1)
# Case II theta range check: theta <= (1+4eta)/3 < 3/4
print("thetabar max (Case II, lam>=3eta):", Fr(1,3)*(1+Fr(4,13)))
