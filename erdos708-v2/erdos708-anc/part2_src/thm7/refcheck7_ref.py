# Referee's own checker for Theorem 7 (hall9 notes section 4), written from the notes' formulas.
# Extends refcheck6.py (Theorem 6 checker): adds the (J5)/(J5x) Case 1 branches, the Lemma W' Case 2 coefficients,
# and the Prop V''' side condition (A = 2..40). Decimal 60 digits for the X/XV conditions; exact Fractions for side conditions.
import sys
from decimal import Decimal as D, getcontext
from fractions import Fraction as F
from math import ceil
getcontext().prec=60
_argv=sys.argv; sys.argv=sys.argv[:1]  # keep refcheck6's own loop silent on import
import refcheck6 as R6
sys.argv=_argv
def sq(x): return x.sqrt()
def cbrt(x): return x**(D(1)/3)
def phi(t): return t-1 if t>=2 else t*t/4
def x7(C,T,sig,k,n):
    lam=min(D(1)/2,1/C); u=cbrt((1+D(1)/sig)**2/(C*C*n))
    eps=max(2/sq(D(k)),D(4)/k)
    j_old=1/T+(1+eps)*(1+D(1)/sig)**2/C<=1
    j_new=1/T+u+lam*(1+D(1)/sig)**2<=1
    if not (j_old or j_new): return False
    Tp=T*(1+D(1)/sig); th=min(phi(Tp)/(2*C),max((Tp-C/2)/4,Tp/8))
    if not th<1: return False
    if not (D('0.5')*sq(T/sig)+1/(2*sq(T*k))<=(1-th)*sq(C/Tp)): return False
    return 1<=(1-th)*sq(C*k/Tp)
def xv7(C,T,sig,k,n):
    if not T>1: return False
    lam=min(D(1)/2,1/C); u=cbrt((1+D(1)/sig)**2/(C*C*n)); w=cbrt((1+D(1)/sig)/(C*n*n))
    eta=D(1)/sig+1/(T*k)
    mu=4/(C*k); eps=max(sq(mu),mu); ev=max(2*mu/C,(1+2/C)*sq(mu)-1); eh=max(eps,ev)
    j_old=T>=(1+eh)*C/2 and 1/T-(1+eh)*C/(4*T*T)+(1+eh)*(1+eta)**2/C<=1
    j_new=1/T+u+w/T+lam*(1+eta)**2<=1
    if not (j_old or j_new): return False
    T2=T-C/2+D(1)/k
    if not T2>0: return False
    T2p=T2*(1+D(1)/sig); T3=T+T2/sig+D(1)/k
    thV=min(T3/(2*C),max((T3+1-C/2)/4,(T3+1)/8)); k5=1-thV
    if not k5>0: return False
    if not (D('0.5')*sq(T2/sig)+D(3)/(2*sq(T2*k))<=k5*sq(C/T2p)): return False
    return 2<=k5*sq(C*k/T2p)
def v3side(Cf,n,A):
    M=Cf*n*n
    if not (n>=8 and 2*M>=(n+5)*(2*n-1) and M>(n+1)**2): return False
    rho=F(A,A-1); B=0; p=F(1)
    while p<4/Cf: p*=rho; B+=1
    m1=B*(A-1)+1
    if not ((A+1)*Cf>8 and (A+1)*Cf*n/4-F(A*(A+1),2)>=2*n-1): return False
    for m in range(2,m1):
        need=n+F(m*(m+1),2)-1
        if Cf*n-3>=need: continue
        good=False
        for K in range(2,min(A,ceil(F(m,B)))+1):
            cK=K-F(K*(K-1),2*A)
            if Cf*cK>2 and Cf*n*cK/2-F(K*(K+1),2)>=need: good=True; break
        if not good: return False
    return True
def side(Cf,n): return R6.side(Cf,n) or any(v3side(Cf,n,A) for A in range(2,41))
def ok(Cs,n):
    Cf=F(Cs); C=D(Cs)
    if n<4 or not side(Cf,n): return None
    sig,kn,kp=R6.params(Cf,n)
    a=next((i for i in range(2000,12001) if x7(C,C*i/4000,sig,kn,n)),None)
    if a is None: return None
    b=next((i for i in range(2000,12001) if xv7(C,C*i/4000,sig,kp,n)),None)
    return None if b is None else (a,b)
for arg in sys.argv[1:]:
    Cs,n0=arg.split(':'); n0=int(n0)
    print(Cs,n0,"ok(n0)",ok(Cs,n0),"ok(n0-1)",ok(Cs,n0-1),flush=True)
