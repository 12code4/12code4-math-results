# hall8: refcheck.py of thm5 with the side condition 'Prop V' or Prop V''' (exact Fractions); recheck of Theorem 6's n0 table, written from the formulas in hall7/notes.md section 3.4 (not from table6.py).
# 60-digit Decimal, strict/non-strict exactly as stated, no margin. Floors done in exact integer arithmetic.
import sys
from decimal import Decimal as D, getcontext
from fractions import Fraction as F
from math import isqrt
getcontext().prec=60
def sq(x): return x.sqrt()
def floor_sqrt_frac(fr):  # floor(sqrt(p/q))
    p,q=fr.numerator,fr.denominator; s=isqrt(p//q)
    while (s+1)**2*q<=p: s+=1
    while s*s*q>p: s-=1
    return s
def params(Cf,n):
    sig=floor_sqrt_frac(Cf*n)+1
    kn=floor_sqrt_frac(Cf*n*n/4)+1          # floor(n sqrt(C)/2)+1
    kp=(Cf*n/2).__floor__()+1                # floor(Cn/2)+1
    return sig,kn,kp
def phi(t): return t-1 if t>=2 else t*t/4
def x4(C,T,sig,k):
    eps=max(2/sq(D(k)),D(4)/k)
    if not (1/T+(1+eps)*(1+D(1)/sig)**2/C<=1): return False
    Tp=T*(1+D(1)/sig); th=phi(Tp)/(2*C)
    if not th<1: return False
    if not (D('0.5')*sq(T/sig)+1/(2*sq(T*k))<=(1-th)*sq(C/Tp)): return False
    return 1<=(1-th)*sq(C*k/Tp)
def xv(C,T,sig,k):
    mu=4/(C*k); eps=max(sq(mu),mu); ev=max(2*mu/C,(1+2/C)*sq(mu)-1); eh=max(eps,ev); eta=D(1)/sig+1/(T*k)
    if not T>1: return False
    if not T>=(1+eh)*C/2: return False
    if not (1/T-(1+eh)*C/(4*T*T)+(1+eh)*(1+eta)**2/C<=1): return False
    T2=T-C/2+D(1)/k
    if not T2>0: return False
    T2p=T2*(1+D(1)/sig); T3=T+T2/sig+D(1)/k; k3=1-T3/(2*C)
    if not k3>0: return False
    if not (D('0.5')*sq(T2/sig)+D(3)/(2*sq(T2*k))<=k3*sq(C/T2p)): return False
    return 2<=k3*sq(C*k/T2p)
def sideV1(Cf,n):
    M=Cf*n*n
    return n>=8 and M>=F(4,3)*n*n and 21*M>=32*n*n+80*n and 2*M>=(n+5)*(2*n-1) and M>(n+1)**2
def sideV2(Cf,n):   # Prop V'' of hall8, exact rationals, written from notes.md section 2
    M=Cf*n*n
    return (n>=8 and M>=F(4,3)*n*n and F(5,4)**5*M>=4*n*n and F(21,16)*M/n-6>=n+119
            and F(7,5)*M/n-10>=n+209 and F(3,2)*M/n-15>=2*n-1 and 2*M>=(n+5)*(2*n-1) and M>(n+1)**2)
def side(Cf,n): return sideV1(Cf,n) or sideV2(Cf,n)
def ok(Cs,n):
    Cf=F(Cs); C=D(Cs)
    if not side(Cf,n): return None
    sig,kn,kp=params(Cf,n)
    a=next((i for i in range(2000,12001) if x4(C,C*i/4000,sig,kn)),None)
    if a is None: return None
    b=next((i for i in range(2000,12001) if xv(C,C*i/4000,sig,kp)),None)
    return None if b is None else (a,b)
for arg in sys.argv[1:]:
    Cs,n0=arg.split(':'); n0=int(n0)
    print(Cs,n0,"ok(n0)",ok(Cs,n0),"ok(n0-1)",ok(Cs,n0-1),flush=True)
