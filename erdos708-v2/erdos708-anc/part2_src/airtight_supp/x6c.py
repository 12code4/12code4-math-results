from mpmath import mp, mpf, sqrt, cbrt, polyroots, im, re
from fractions import Fraction as F
import sys
mp.dps=40
Tgrid=[mpf(i)/100 for i in range(110,451)]
def Gmin(M0,Yh,lo,hi):
    sM=sqrt(M0)
    G=lambda u: sM*u-Yh*u**3/(2*sM)+u**5/(2*sM)-Yh/2-u**2/2
    # G'(u)= sM - 3Yh u^2/(2sM) + 5u^4/(2sM) - u
    cs=[5/(2*sM),0,-3*Yh/(2*sM),-1,sM]
    pts=[lo,hi]
    for r in polyroots(cs,maxsteps=200,extraprec=100):
        if abs(im(r))<mpf(10)**-20 and lo<re(r)<hi: pts.append(re(r))
    return min(G(u) for u in pts)
def x6c(n,c,T):
    M0=c*n*n; M1=mpf(n*n); tau0=M0/(2*n); m0=cbrt(M0)
    if not (tau0**2>=2*n and m0<=tau0 and M0>27): return False
    sig=sqrt(M0/n); X=1/cbrt(M0); eta=min(1/sig,X/(1-X)); A=1+eta
    om=cbrt((1+1/sig)/M0); omp=min(om,1/(cbrt(M0)-1))
    for t in (tau0,m0):
        if not n*(A**2/t**2+A**2*t/M0)+max(0,1-A/t-A*t**2/M0)/T<1: return False
    if not (1+3*M1/(2*n*(cbrt(M1)-1)**2*(1-omp))+A*M1/(2*n*n))/T<1: return False
    Yh=T*n*A
    Psi= tau0*(Yh-tau0) if Yh>=2*tau0 else Yh**2/4
    th=Psi/(2*M0)
    if not th<1: return False
    hi=min(tau0,Yh/2)
    if m0<=hi:
        if Gmin(M0,Yh,sqrt(m0),sqrt(hi))<0: return False
    if tau0<=Yh/2:
        if sqrt(M0*tau0)*(1-th)-Yh/2-tau0/2<0: return False
    return True
def passes(n,c):
    for T in Tgrid:
        if x6c(n,c,T): return T
    return None
c=mpf(F(sys.argv[1]).numerator)/F(sys.argv[1]).denominator
a,b=int(sys.argv[2]),int(sys.argv[3])
fails=[n for n in range(a,b+1) if passes(n,c) is None]
print(sys.argv[1],'fails in',[a,b],':',fails[:10],'...',fails[-5:] if fails else '', 'count',len(fails))
