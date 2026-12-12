# Rows D1L, D2cL (Prop E.3 = Lemma B.18 + Lemma B.19), own implementation.
import math, sys
from fractions import Fraction as F
import numpy as np
def Psi(Z,tau): return tau*(Z-tau) if Z>=2*tau else Z*Z/4
def gmin(dl,M,Z,Y,U,b,lo,hi):
    # min over u in [lo,hi] of G(u;Y,Z)
    sM=math.sqrt(M)
    G=lambda u: dl*(sM*u-Z*u**3/(2*sM)+u**5/(2*sM))-U/2*Y-b*u*u
    pts=[lo,hi]
    for r in np.roots([dl*5/(2*sM),0,-dl*3*Z/(2*sM),-2*b,dl*sM]):
        if abs(r.imag)<1e-9 and lo<r.real<hi: pts.append(r.real)
    return min(G(u) for u in pts)
def row(n,c,T,lam,kind,slack=0.0):
    M=c*n*n
    if kind=='D1L': kmax=n+1; ym=math.sqrt(M); klo=ym
    else: kmax=n+3; ym=2*M/(2*n-1); klo=ym
    sig=math.sqrt(M/kmax); X=M**(-1/3); eta=min(1/sig,X/(1-X)); A=1+eta
    m0=M**(1/3); tau=M/(2*n); d=ym-1
    if not (m0<=d and A<=2 and m0<tau): return False
    for t in (tau,m0):
        P0=A*A/t**2+A*A*t/M
        P1=1-2*d*A*A/t**2+A/t+A*t*(2*ym-t-2*d*A)/M
        P2=A*A*d*d/t**2-A*d/t+A*d*t*(A*d-2*ym+t)/M
        for k in (klo,kmax):
            f=lambda x: k*P0+P1*x+P2*x*x/k
            cand=[f(0),f(1/T)]
            if P2<0:
                xv=-P1*k/(2*P2)
                if 0<xv<1/T: cand.append(f(xv))
            if max(cand)>=1-slack: return False
    # Case 2, Lemma B.19
    dl=(1+lam)/2; rho=2*lam/(1+lam); E=2; U=2-lam; b=1+lam/2
    ymax=min(kmax,T*kmax+1)
    Yb=lambda y: A*(T*kmax+1-y); Zb=lambda y: Yb(y)+2*rho*y
    for j in range(16):
        ya=ym+(ymax-ym)*j/16; yb=ym+(ymax-ym)*(j+1)/16
        if not Yb(ya)>m0: continue
        if not Psi(max(Zb(ya),Zb(yb)),tau)/(2*M)<1-slack: return False
        yh=min(tau,Yb(ya))
        if not dl*math.sqrt(M/yh)*(1-rho*yh*yb/M)>=E+slack: return False
        hi=min(tau,Yb(ya)/2)
        if hi>=m0:
            for y in (ya,yb):
                if gmin(dl,M,Zb(y),Yb(y),U,b,math.sqrt(m0),math.sqrt(hi))<slack: return False
        if tau<=Yb(ya)/2:
            for y in (ya,yb):
                Gt=dl*(1-Psi(Zb(y),tau)/(2*M))*math.sqrt(M*tau)-U/2*Yb(y)-b*tau
                if Gt<slack: return False
    return True
Ts=[i/100 for i in range(150,451)]; Ls=[j/8 for j in range(9)]
def find(n,c,kind,slack=0.0):
    for T in Ts:
        for l in Ls:
            if row(n,c,T,l,kind,slack): return (T,l)
    return None
if __name__=='__main__':
    kind=sys.argv[1]; c=float(F(sys.argv[2])); a,b=int(sys.argv[3]),int(sys.argv[4]); step=int(sys.argv[5]) if len(sys.argv)>5 else 1
    fails=[]
    for n in list(range(a,b+1,step))+([b] if (b-a)%step else []):
        if find(n,c,kind,1e-9) is None: fails.append(n)
    print(kind,sys.argv[2],[a,b,step],'fails',fails[:10],fails[-3:],len(fails),flush=True)
