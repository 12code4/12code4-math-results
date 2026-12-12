from mpmath import mp, mpf, sqrt, cbrt
from fractions import Fraction as F
import sys
mp.dps=40
Ts=[mpf(i)/100 for i in range(110,401)]; Ls=[mpf(j)/4 for j in range(5)]
def base(n,c):
    M=c*n*n; sig=sqrt(M/n); X=1/cbrt(M); eta=min(1/sig,X/(1-X))
    om=cbrt((1+1/sig)/M); omp=min(om,1/(cbrt(M)-1)); return M,eta,omp
def Psi(Z,tau): return tau*(Z-tau) if Z>=2*tau else Z**2/4
def case2(n,c,T,lam,M,eta):
    tau=M/(2*n); Lmin=M/(2*n-1)-1
    dl=(1+lam)/2; rho=2*lam/(1+lam); E=2; U=2-lam; b=1+lam/2
    Yh=(T*n-Lmin)*(1+eta)
    Zh=max((T*n-L)*(1+eta)+2*rho*(L+1) for L in (Lmin,mpf(n-1)))
    th=Psi(Zh,tau)/(2*M); kap=dl*(1-th); return tau,Lmin,dl,rho,E,U,b,Yh,Zh,th,kap
def xv6(n,c,T,lam):
    M,eta,omp=base(n,c); A0=1+eta; km=M/(2*n-1); ts=c/2
    a0=n*omp**2+A0**2/2; a1=1+omp+A0/km-ts/2; a2=1/(2*km**2)
    if not (a0<1 and a0+a1/T+a2/T**2<1): return False
    tau,Lmin,dl,rho,E,U,b,Yh,Zh,th,kap=case2(n,c,T,lam,M,eta)
    if Lmin>=n-1: return True
    return kap>0 and max(2*sqrt(Yh),(2-lam)/2*Yh*M**(-mpf(1)/6)+(1+lam/2)*M**(mpf(1)/6))<=kap*sqrt(M)
def xv7(n,c,T,lam):
    M,eta,omp=base(n,c); A=1+eta; m0=cbrt(M); tau=M/(2*n); ym=M/(2*n-1); d=ym-1
    if not (T>1 and m0<=d and A<=2 and m0<tau and (T-1)*(1-omp)>=1): return False
    for t in (tau,m0):
        P0=A**2/t**2+A**2*t/M
        P1=1-2*d*A**2/t**2+A/t+A*t*(2*ym-t-2*d*A)/M
        P2=A**2*d**2/t**2-A*d/t+A*d*t*(A*d-2*ym+t)/M
        for k in (ym,mpf(n)):
            f=lambda x: k*P0+P1*x+P2*x**2/k
            cand=[f(0),f(1/T)]
            if P2<0:
                xv=-P1*k/(2*P2)
                if 0<xv<1/T: cand.append(f(xv))
            if max(cand)>=1: return False
    tau,Lmin,dl,rho,E,U,b,Yh,Zh,th,kap=case2(n,c,T,lam,M,eta)
    if Lmin>=n-1: return True
    if not th<1: return False
    if not 2*sqrt(min(tau,Yh))<=kap*sqrt(M): return False
    ulo=M**(mpf(1)/6); uhi=sqrt(min(tau,Yh/2))
    if not ulo<=uhi: return False
    u1=max(ulo,min(uhi,sqrt(3*Zh/10)))
    sM=sqrt(M)
    G=lambda u: dl*(sM*u-Zh*u**3/(2*sM)+u**5/(2*sM))-U/2*Yh-b*u**2
    Gt=lambda u: kap*sM*u-U/2*Yh-b*u**2
    if G(ulo)<0 or G(u1)<0: return False
    if u1<uhi and (Gt(u1)<0 or Gt(uhi)<0): return False
    if tau<=Yh/2 and Gt(sqrt(tau))<0: return False
    return True
def anyp(fn,n,c): return any(fn(n,c,T,l) for T in Ts for l in Ls)
if __name__=='__main__':
    mode=sys.argv[1]; c=F(sys.argv[2]); cm=mpf(c.numerator)/c.denominator
    if mode=='xv6':
        n=int(sys.argv[3])
        while not anyp(xv6,n,cm): n+=1
        print('XV6',sys.argv[2],'n0=',n,'fail n0-1:',not anyp(xv6,n-1,cm),'window ok:',all(anyp(xv6,m,cm) for m in range(n,n+40)),flush=True)
    else:
        a,b=int(sys.argv[3]),int(sys.argv[4])
        fails=[n for n in range(a,b+1) if not anyp(xv7,n,cm)]
        print('XV7',sys.argv[2],[a,b],'fails:',fails[:8],fails[-5:],len(fails),flush=True)
