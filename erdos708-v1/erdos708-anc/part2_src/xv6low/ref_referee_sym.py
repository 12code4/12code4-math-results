import sympy as sp
A,w,xi,t,M,ym,d,y,B=sp.symbols('A w xi t M y_m d y B',positive=True)
# g_t(y) with Ybar=A(B-y), Z=Ybar+2y ; F=Y^2/t^2+Y/t+Y t (Z-t)/M
Yb=A*(B-y); Z=Yb+2*y
F=Yb**2/t**2+Yb/t+Yb*t*(Z-t)/M
dF=sp.simplify(sp.diff(F,y)-(-2*A**2*(B-y)/t**2-A/t+(t/M)*(-2*A*(A-1)*(B-y)-A*(2*y-t))))
print('dg/dy formula diff:',dF)
# Phi: with Lam=1/xi, B=Lam+1, y=ym, d=ym-1
Lam=1/xi
g=F.subs({B:Lam+1,y:ym})
Phi=sp.expand(xi+xi**2*g)
P0=A**2/t**2+A**2*t/M
P1=1-2*d*A**2/t**2+A/t+A*t*(2*ym-t-2*d*A)/M
P2=A**2*d**2/t**2-A*d/t+A*d*t*(A*d-2*ym+t)/M
print('Phi expansion diff:',sp.simplify((Phi-(P0+P1*xi+P2*xi**2)).subs(d,ym-1)))
