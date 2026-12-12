"""Fresh referee: check the Remark: s^2 coefficient of f for W=s+a s^2, q=1+s+b s^2 is a^2/2-3a-3b/2+65/6,
and W q^-mu-(q-1) at order s^2 is proportional to (a-1-b)."""
import sympy as sp
s, a, b = sp.symbols('s a b')
W = s + a*s**2; q = 1 + s + b*s**2; m = 1/(2*s) - 1
Q = 1 + 2*W + q*W**2; L = sp.log(q)
y = q*W/(1+q*W); pi1 = (2*W + 2*q*W**2)/Q; pi2 = 2*q*W**2/Q
D1 = y + m*pi1; D2 = -y**2 + m*(pi2 - pi1**2)
D3 = 2*y**3 + m*(2*pi1**3 - 3*pi1*pi2); D4 = -6*y**4 + m*(12*pi1**2*pi2 - 3*pi2**2 - 6*pi1**4)
R2 = D2 + D1**2; R3 = D3 + 3*D1*D2 + D1**3; R4 = D4 + 4*D1*D3 + 3*D2**2 + 6*D1**2*D2 + D1**4
corr = 1 - L/2*R2 + L**2/8*(R4 + 4*R3 + 2*R2)
f = sp.exp(sp.log(1+q*W) + m*sp.log(Q) - 1)*corr/(q*(1+a*s))
ser = sp.series(f, s, 0, 3).removeO()
c2 = sp.simplify(ser.coeff(s, 2))
print("s^2 coeff:", sp.expand(c2), " minus claim:", sp.simplify(c2 - (a**2/2 - 3*a - sp.Rational(3,2)*b + sp.Rational(65,6))))
mu = q*W/(1+q*W) + m*2*W*(1+q*W)/Q
print("W q^-mu - (q-1):", sp.factor(sp.expand(sp.series(W*q**(-mu) - (q-1), s, 0, 3).removeO())))
