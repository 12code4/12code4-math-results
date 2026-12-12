import sympy as sp
lam,eta=sp.symbols('lambda eta',positive=True)
n=1/eta**2; p=lam/eta
th=1/p+(1+1/p)*eta
print('theta form ok:',sp.simplify(th-eta*(1+lam+eta)/lam)==0)
# n h(th)>=1  <=> 2 n sqrt(th(1-th)/p) >= 1+n th ; squared: 4 n^2 th(1-th)/p - (1+n th)^2 >= 0
expr=4*n**2*th*(1-th)/p-(1+n*th)**2
K=(lam+1+eta)*(3-lam-5*eta)-4*eta*(1+eta)*(1+(1+eta)/lam)-lam*(2*eta*(lam+1+eta)+lam*eta**2)
r=sp.simplify(expr/K)
print('ratio expr/K =',r)
print('K(7/4,1/9)=',K.subs({lam:sp.Rational(7,4),eta:sp.Rational(1,9)}))
k3=sp.expand(K.subs(lam,3*eta)); print('K(3eta,eta)=',k3, ' at 1/9:',k3.subs(eta,sp.Rational(1,9)))
print('dK/deta:',sp.factor(sp.diff(K,eta)))
# Case 2a constants
print(sp.N(5*sp.sqrt(3)/12-sp.Rational(1,2),10), sp.N(sp.Rational(3,2)-sp.sqrt(3)/4,10))
c2a=lambda m: (5*sp.sqrt(3)/12-sp.Rational(1,2))*m-(sp.Rational(3,2)-sp.sqrt(3)/4)*sp.sqrt(m)-1
print('2a at 31,32:',sp.N(c2a(31)),sp.N(c2a(32)))
h2=lambda t: sp.sqrt(2*t*(1-t))-t
print('81 h2(13/27)-1=',sp.N(81*h2(sp.Rational(13,27))-1))
lamv=sp.Rational(7,4); print('case I:', 9*(lamv-1/lamv-1)-1/lamv-1)
