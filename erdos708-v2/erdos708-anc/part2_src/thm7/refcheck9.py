# hall9: second, independently written checker for Theorem 7's n0 table (from notes.md section 4, not from table9.py).
# Integer parameters in exact arithmetic; X/XV inequalities in 60-digit Decimal (strict as stated, no margin);
# side conditions (V', V'', V''') in exact Fractions.  usage: refcheck9.py C:n0 [C:n0 ...]
import sys
from decimal import Decimal as D, getcontext
from fractions import Fraction as F
from math import isqrt
getcontext().prec=60
def fl_sqrt(fr):                       # floor(sqrt(fr)) for a Fraction
    p,q=fr.numerator,fr.denominator; s=isqrt(p//q)
    while (s+1)*(s+1)*q<=p: s+=1
    while s*s*q>p: s-=1
    return s
def cb(x):                             # cube root of a positive Decimal (Newton, 60 digits)
    y=D(1)
    for _ in range(400): y=(2*y+x/(y*y))/3
    return y
def P(Cf,n): return fl_sqrt(Cf*n)+1, fl_sqrt(Cf*n*n/4)+1, (Cf*n/2).__floor__()+1
def phi(t): return t-1 if t>=2 else t*t/4
def Xok(C,T,n,sig,k):
    s1=D(1)/sig
    old=1/T+(1+max(2/k.sqrt(),4/k))*(1+s1)**2/C<=1
    new=1/T+cb((1+s1)**2/(C*C*n))+min(D('0.5'),1/C)*(1+s1)**2<=1
    if not (old or new): return False
    Tp=T*(1+s1); th=min(phi(Tp)/(2*C), max((Tp-C/2)/4, Tp/8))
    if not th<1: return False
    return (T/sig).sqrt()/2+1/(2*(T*k).sqrt())<=(1-th)*(C/Tp).sqrt() and 1<=(1-th)*(C*k/Tp).sqrt()
def XVok(C,T,n,sig,k):
    s1=D(1)/sig; eta=s1+1/(T*k)
    mu=4/(C*k); e=max(mu.sqrt(),mu); ev=max(2*mu/C,(1+2/C)*mu.sqrt()-1); eh=max(e,ev)
    old=T>=(1+eh)*C/2 and 1/T-(1+eh)*C/(4*T*T)+(1+eh)*(1+eta)**2/C<=1
    new=1/T+cb((1+s1)**2/(C*C*n))+cb((1+s1)/(C*n*n))/T+min(D('0.5'),1/C)*(1+eta)**2<=1
    if not (T>1 and (old or new)): return False
    T2=T-C/2+D(1)/k
    if not T2>0: return False
    T2p=T2*(1+s1); T3=T+T2*s1+D(1)/k
    ka=1-min(T3/(2*C), max((T3+1-C/2)/4,(T3+1)/8))
    if not ka>0: return False
    return (T2/sig).sqrt()/2+3/(2*(T2*k).sqrt())<=ka*(C/T2p).sqrt() and 2<=ka*(C*k/T2p).sqrt()
def V3(Cf,n,A):                        # Prop V''' at M = C n^2 with bins of ratio A/(A-1)
    if not (n>=8 and 2*Cf*n*n>=(n+5)*(2*n-1) and Cf*n*n>(n+1)**2): return False
    if not ((A+1)*Cf>8 and (A+1)*Cf*n/4-F(A*(A+1),2)>=2*n-1): return False
    B=0
    while F(A,A-1)**B<4/Cf: B+=1
    for m in range(2,B*(A-1)+1):
        need=n+F(m*(m+1),2)-1
        good=Cf>1 and Cf*n-3>=need
        K=2
        while not good and K<=min(A,(m+B-1)//B):
            c=K-F(K*(K-1),2*A)
            good=Cf*c>2 and Cf*n*c/2-F(K*(K+1),2)>=need; K+=1
        if not good: return False
    return True
def side(Cf,n):
    M=Cf*n*n
    v1=n>=8 and 3*Cf>=4 and 21*M>=32*n*n+80*n and 2*M>=(n+5)*(2*n-1) and M>(n+1)**2
    v2=(n>=8 and 3*M>=4*n*n and F(5,4)**5*M>=4*n*n and 21*M>=16*n*n+2000*n and 7*M>=5*n*n+1095*n
        and 3*M>=4*n*n+28*n and 2*M>=(n+5)*(2*n-1) and M>(n+1)**2)
    return v1 or v2 or any(V3(Cf,n,A) for A in range(2,41))
def ok(Cs,n):
    Cf=F(Cs); C=D(Cs)
    if not side(Cf,n): return None
    sig,kn,kp=P(Cf,n)
    a=next((i for i in range(2000,12001) if Xok(C,C*i/4000,n,sig,D(kn))),None)
    if a is None: return None
    b=next((i for i in range(2000,12001) if XVok(C,C*i/4000,n,sig,D(kp))),None)
    return None if b is None else (a,b)
for arg in sys.argv[1:]:
    Cs,n0=arg.split(':'); n0=int(n0)
    print(Cs,n0,"ok(n0)",ok(Cs,n0),"ok(n0-1)",ok(Cs,n0-1),flush=True)
