import sys, time, mpmath
from mpmath import mp, mpf
from green import Green
t=time.time()
for d in (3,4,5,6):
    G1=Green(d,6,nodes=40); G2=Green(d,6,nodes=56,J=26)
    xs=[(0,)*d,(1,)+(0,)*(d-1),(2,1)+(0,)*(d-2),(6,0)+(0,)*(d-2),(3,2,1)+(0,)*(d-3)]
    for x in xs:
        print(d,x,mpmath.nstr(G1.C(x),25),'diff(40 vs 56 nodes, J24 vs 26)',mpmath.nstr(G1.C(x)-G2.C(x),3))
    # Laplace check
    for x in xs[:3]+xs[4:]:
        s=G2.C(x)
        for i in range(d):
            for sg in (1,-1):
                y=list(x); y[i]+=sg; s-=G2.C(y)/(2*d)
        print('  Laplace residual at',x,mpmath.nstr(s,5))
    if d==3:
        w=mpmath.sqrt(6)/(32*mp.pi**3)*mpmath.gamma(mpf(1)/24)*mpmath.gamma(mpf(5)/24)*mpmath.gamma(mpf(7)/24)*mpmath.gamma(mpf(11)/24)
        print('  Watson C(0) =',mpmath.nstr(w,25),'diff',mpmath.nstr(G2.C((0,0,0))-w,3))
print('time',time.time()-t)
