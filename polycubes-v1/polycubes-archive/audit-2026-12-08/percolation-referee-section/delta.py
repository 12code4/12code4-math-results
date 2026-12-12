import sympy as sp
s,C,b,g=sp.symbols('s C beta gamma',positive=True)
p = s/(1-sp.Rational(5,2)*s+2*C*s**2)
q = 1+s+b*s**2+g*s**3
a = 1-p+p/q; eps=1-a
c1 = 1/eps+1/(2-eps); alpha=q-1+c1
L=sp.log(q); mu=-sp.log(a)/L
X = sp.log(1+(q-1)/c1) - sp.log(1+mu)
lP = sp.log(p*alpha*mu/(1+mu)) + (1/s-2)*L + X/mu
ser=sp.series(lP,s,0,3).removeO()
ser=sp.expand(sp.simplify(ser))
print([sp.simplify(ser.coeff(s,i)) for i in range(3)])
