# hall12: Props X5 / XV5 of Theorem 7 written out for any 0 < C <= 2 (here C < 1), from Theorem 7 section 4.
# Integer parameters exact (Fractions); inequalities in 60-digit Decimal, strict as stated, no margin.
# T grid: T = i/4000, i = 2000..12000 (independent of C, since 3C < 2 for small C).
# usage: xvc.py C [C ...]  -> least n with X ok and least n with XV ok (bisection + full scan below), Decimal.
import sys
from decimal import Decimal as D, getcontext
from fractions import Fraction as F
from math import isqrt
getcontext().prec=60
ONE=D(1); HALF=D(1)/2
def fsq(fr):          # floor(sqrt(fr)), fr a nonnegative Fraction
    return isqrt(fr.numerator//fr.denominator) if fr.denominator==1 else isqrt(int(fr))  # int() floors for >=0
_cc={}
def croot(x):
    if x in _cc: return _cc[x]
    y=ONE
    for _ in range(300): y=(2*y+x/(y*y))/3
    _cc[x]=y; return y
def params(Cf,n):
    sig=fsq(Cf*n)+1                # sigma^2 > M/k >= M/n >= C n
    kX=fsq(Cf*n*n/4)+1             # V(P) empty, M < 4k^2: k > sqrt(M)/2 >= n sqrt(C)/2
    kV=int(Cf*n/2)+1               # V(P) = {v}: k > y_v > M/(2n) >= C n/2
    return sig,kX,kV
def Dec(fr): return D(fr.numerator)/D(fr.denominator)
def lamC(C): return min(HALF,ONE/C)
def X(Cf,T,n):
    C=Dec(Cf); sig,k,_=params(Cf,n); sig=D(sig); k=D(k); a=ONE/sig
    eps=max(2/k.sqrt(),4/k)
    J1 = 1/T+(1+eps)*(1+a)**2/C<=1
    J5x= 1/T+croot((1+a)**2/(C*C*n))+lamC(C)*(1+a)**2<=1
    if not (J1 or J5x): return False
    Tp=T*(1+a); ph=Tp-1 if Tp>=2 else Tp*Tp/4
    th=min(ph/(2*C), max((Tp-C/2)/4, Tp/8))
    if not th<1: return False
    return (T/sig).sqrt()/2+1/(2*(T*k).sqrt())<=(1-th)*(C/Tp).sqrt() and 1<=(1-th)*(C*k/Tp).sqrt()
def XV(Cf,T,n):
    C=Dec(Cf); sig,_,k=params(Cf,n); sig=D(sig); k=D(k); a=ONE/sig
    if not T>1: return False
    eta=a+1/(T*k); mu=4/(C*k)
    e=max(mu.sqrt(),mu); ev=max(2*mu/C,(1+2/C)*mu.sqrt()-1); eh=max(e,ev)
    J1p= T>=(1+eh)*C/2 and 1/T-(1+eh)*C/(4*T*T)+(1+eh)*(1+eta)**2/C<=1
    J5 = 1/T+croot((1+a)**2/(C*C*n))+croot((1+a)/(C*n*n))/T+lamC(C)*(1+eta)**2<=1
    if not (J1p or J5): return False
    T2=T-C/2+1/k
    if not T2>0: return False
    T2p=T2*(1+a); T3=T+T2*a+1/k
    th=min(T3/(2*C), max((T3+1-C/2)/4,(T3+1)/8)); ka=1-th
    if not ka>0: return False
    return (T2/sig).sqrt()/2+3/(2*(T2*k).sqrt())<=ka*(C/T2p).sqrt() and 2<=ka*(C*k/T2p).sqrt()
def grid(f,Cf,n,step=1):
    for i in range(2000,12001,step):
        if f(Cf,D(i)/4000,n): return i
    return None
import math
def Xf(Cf,T,n):
    C=float(Cf); sig,k,_=params(Cf,n); a=1/sig
    eps=max(2/math.sqrt(k),4/k)
    if not (1/T+(1+eps)*(1+a)**2/C<=1+1e-12 or 1/T+((1+a)**2/(C*C*n))**(1/3)+min(.5,1/C)*(1+a)**2<=1+1e-12): return False
    Tp=T*(1+a); ph=Tp-1 if Tp>=2 else Tp*Tp/4
    th=min(ph/(2*C), max((Tp-C/2)/4, Tp/8))
    if not th<1: return False
    return math.sqrt(T/sig)/2+1/(2*math.sqrt(T*k))<=(1-th)*math.sqrt(C/Tp)+1e-12 and 1<=(1-th)*math.sqrt(C*k/Tp)+1e-12
def XVf(Cf,T,n):
    C=float(Cf); sig,_,k=params(Cf,n); a=1/sig
    if not T>1: return False
    eta=a+1/(T*k); mu=4/(C*k)
    e=max(math.sqrt(mu),mu); ev=max(2*mu/C,(1+2/C)*math.sqrt(mu)-1); eh=max(e,ev)
    J1p= T>=(1+eh)*C/2 and 1/T-(1+eh)*C/(4*T*T)+(1+eh)*(1+eta)**2/C<=1+1e-12
    J5 = 1/T+((1+a)**2/(C*C*n))**(1/3)+((1+a)/(C*n*n))**(1/3)/T+min(.5,1/C)*(1+eta)**2<=1+1e-12
    if not (J1p or J5): return False
    T2=T-C/2+1/k
    if not T2>0: return False
    T2p=T2*(1+a); T3=T+T2*a+1/k
    ka=1-min(T3/(2*C), max((T3+1-C/2)/4,(T3+1)/8))
    if not ka>0: return False
    return math.sqrt(T2/sig)/2+3/(2*math.sqrt(T2*k))<=ka*math.sqrt(C/T2p)+1e-12 and 2<=ka*math.sqrt(C*k/T2p)+1e-12
def gridf(f,Cf,n):
    for i in range(2000,12001):
        if f(Cf,i/4000,n): return i
    return None
def first(f,Cf,lo=8,hi=10**7):
    ff={X:Xf,XV:XVf}[f]
    while gridf(ff,Cf,hi) is None: hi*=2
    while hi-lo>1:
        mid=(lo+hi)//2
        if gridf(ff,Cf,mid) is not None: hi=mid
        else: lo=mid
    # settle in Decimal: move up while Decimal fails at hi, down while Decimal passes at hi-1
    while grid(f,Cf,hi) is None: hi+=1
    while hi>8 and grid(f,Cf,hi-1) is not None: hi-=1
    return hi
def _unused(f,Cf,lo=8,hi=10**7):
    # coarse search (grid step 1 is needed for exactness: we only use bisection to locate, then scan)
    while grid(f,Cf,hi) is None: hi*=2
    while hi-lo>1:
        mid=(lo+hi)//2
        if grid(f,Cf,mid) is not None: hi=mid
        else: lo=mid
    return hi
if __name__=="__main__":
    for s in sys.argv[1:]:
        Cf=F(s)
        nx=first(X,Cf); nv=first(XV,Cf)
        print(s,"X n0",nx,"i",grid(X,Cf,nx),"n0-1:",grid(X,Cf,nx-1),"| XV n0",nv,"i",grid(XV,Cf,nv),"n0-1:",grid(XV,Cf,nv-1),
              "| spot",all(grid(X,Cf,m) is not None and grid(XV,Cf,m) is not None for m in (max(nx,nv)+1,max(nx,nv)+7,2*max(nx,nv),10*max(nx,nv))),flush=True)
