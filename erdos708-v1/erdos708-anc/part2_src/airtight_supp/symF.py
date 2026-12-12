from sympy import *
A,w,xi,t,ym,M,d,q,Ls,y,B=symbols('A w xi t y_m M d q Ls y B',positive=True)
Phi = xi + A**2*w**2/t**2 + (2*q-1)*A*w*xi/t + q*(q-1)*xi**2 + A*w*t*(A*w+(2*ym-t)*xi)/M
P=expand(Phi.subs(w,1-d*xi))
P0=A**2/t**2+A**2*t/M
P1=1-2*d*A**2/t**2+(2*q-1)*A/t+A*t*(2*ym-t-2*d*A)/M
P2=A**2*d**2/t**2-(2*q-1)*A*d/t+q*(q-1)+A*d*t*(A*d-2*ym+t)/M
print([simplify(P.coeff(xi,i)-c) for i,c in enumerate([P0,P1,P2])], P.coeff(xi,3))
F=lambda Y,Z: Y**2/t**2+(2*q-1)*Y/t+q*(q-1)+Y*t*(Z-t)/M
# xi + xi^2 g_t(ym) with D = Ls - (ym - q), xi = 1/Ls
g=F(A*(Ls+q-ym),A*(Ls+q-ym)+2*ym)
print(simplify(1/Ls+g/Ls**2 - Phi.subs({w:(Ls-(ym-q))/Ls,xi:1/Ls})))
gy=F(A*(B-y),A*(B-y)+2*y)
print(simplify(diff(gy,y)-(-2*A**2*(B-y)/t**2-(2*q-1)*A/t-t/M*(2*A*(A-1)*(B-y)+A*(2*y-t)))))
