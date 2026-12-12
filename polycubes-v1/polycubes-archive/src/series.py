import sympy as sp
s,z,m=sp.symbols('s z m',positive=True)
q=1+s-2*s**2
P=1+2*z+q*z**2
Phi=sp.log(1+q*z)+m*sp.log(P)
d1=sp.diff(Phi,z); d2=sp.diff(d1,z); d3=sp.diff(d2,z); d4=sp.diff(d3,z)
# G^{(r)}/G in terms of Phi derivatives (Bell polynomials)
g1=d1; g2=d2+d1**2; g3=d3+3*d1*d2+d1**3; g4=d4+4*d1*d3+3*d2**2+6*d1**2*d2+d1**4
sub={z:s, m:1/(2*s)-1}
R2=sp.simplify((s**2*g2).subs(sub)); R3=(s**3*g3).subs(sub); R4=(s**4*g4).subs(sub)
L=sp.log(q)
logG=(sp.log(1+q*z)+m*sp.log(P)).subs(sub)
corr=1-L*R2/2+L**2/8*(R4+4*R3+2*R2)
f=sp.exp(logG-1)*corr/q
ser=sp.series(f,s,0,5).removeO()
print(sp.nsimplify(sp.expand(ser)))
print([sp.N(ser.coeff(s,k)) for k in range(5)])
