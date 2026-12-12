from sympy import *
A,w,xi,t,ym,M,d,D,B,y,Y,Z=symbols('A w xi t y_m M d D B y Y Z',positive=True)
Phi = xi + A**2*w**2/t**2 + A*w*xi/t + A*w*t*(A*w+(2*ym-t)*xi)/M
# substitute w = 1 - d xi
P = expand(Phi.subs(w,1-d*xi))
c0=P.coeff(xi,0); c1=P.coeff(xi,1); c2=P.coeff(xi,2)
Phi0 = A**2/t**2 + A**2*t/M
Phi1 = 1 - 2*d*A**2/t**2 + A/t + A*t*(2*ym-t-2*d*A)/M
Phi2 = A**2*d**2/t**2 - A*d/t + A*d*t*(A*d-2*ym+t)/M
print(simplify(c0-Phi0), simplify(c1-Phi1), simplify(c2-Phi2), P.coeff(xi,3))
# expansion xi + xi^2 g_t(ym) with D = Lam*-d, xi=1/Lam*: w = D xi
F = lambda Y,Z: Y**2/t**2 + Y/t + Y*t*(Z-t)/M
Ls=symbols('Ls',positive=True)
g = F(A*(Ls+1-ym), A*(Ls+1-ym)+2*ym)
lhs = 1/Ls + g/Ls**2
rhs = Phi.subs({w:(Ls-(ym-1))/Ls, xi:1/Ls})
print(simplify(lhs-rhs))
# dg/dy
gy = F(A*(B-y), A*(B-y)+2*y)
claim = -2*A**2*(B-y)/t**2 - A/t + t/M*(-2*A*(A-1)*(B-y) - A*(2*y-t))
print(simplify(diff(gy,y)-claim))
# B.17 phi''
yy=symbols('yy',positive=True)
phi = sqrt(M/yy)*(1-yy*(Z-yy)/(2*M))
print(simplify(diff(phi,yy,2) - (6*M+Z*yy+3*yy**2)/(8*sqrt(M)*yy**Rational(5,2))))
