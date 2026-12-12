# hall9: n0(C) for Theorem 7.
#  side(n): Prop V' or Prop V'' or Prop V''' (V''' = bins of ratio A/(A-1), any integer A in 2..40)
#  X(n)   : exists T1 on grid with  [Case1: (J1) of X'''' OR (J5x) new]  and Case 2 of X'''' ((theta<1), (K1'))
#  XV(n)  : exists T  on grid with  [Case1: (J1') of XV' OR (J5) new]   and Case 2 of XV' (T>1, (K2''')).
# Float bisection, then Decimal(60) recheck at n0 with the found grid T's (strict, no margin), n0-1 fails on the
# full grid in Decimal, same-T spot monotonicity at 7 larger n.
import sys, math
from decimal import Decimal as D, getcontext
from fractions import Fraction as F
getcontext().prec=60
GRID=range(2000,12001)          # T = C*i/4000
TAU2=True                         # use Lemma W' in Case 2 (set False to reproduce table9_case1only)
class FL:
    sqrt=staticmethod(math.sqrt); one=1.0
    cbrt=staticmethod(lambda x: x**(1.0/3))
class DC:
    sqrt=staticmethod(lambda x: D(x).sqrt()); one=D(1)
    @staticmethod
    def cbrt(x):
        x=D(x); y=D(float(x)**(1.0/3))
        for _ in range(200):
            y2=(2*y+x/(y*y))/3
            if y2==y: break
            y=y2
        return y
def isqrt_floor(x):            # floor(sqrt(x)) for Decimal/float x >= 0, exact for Decimal
    s=int(math.isqrt(int(x)))
    while (s+1)*(s+1)<=x: s+=1
    while s*s>x: s-=1
    return s
def params(C,n,B):
    sig=isqrt_floor(C*n)+1
    if B is DC:
        k1=int((n*C.sqrt()/2).to_integral_value(rounding="ROUND_FLOOR"))+1
        k2=int((C*n/2).to_integral_value(rounding="ROUND_FLOOR"))+1
    else:
        k1=math.floor(n*math.sqrt(C)/2)+1; k2=math.floor(C*n/2)+1
    return sig,k1,k2
def phi(t): return t-1 if t>=2 else t*t/4
def lam(C,B): return min(B.one/2, B.one/C)
def slack_X(C,T,n,B,new=True,old=True):
    sq=B.sqrt; one=B.one
    sig,k,_=params(C,n,B); sig=one*sig; k=one*k; nn=one*n
    c1=[]
    if old:
        eps=max(2/sq(k),4/k); c1.append(1-(1/T+(1+eps)*(1+1/sig)**2/C))
    if new:
        u=B.cbrt((1+1/sig)**2/(C*C*nn))                                  # n * ((1+1/sig)/(C n^2))^(2/3)
        c1.append(1-(1/T+u+lam(C,B)*(1+1/sig)**2))
    s=[max(c1)]
    Tp=T*(1+1/sig); th=phi(Tp)/(2*C)
    if TAU2: th=min(th, max((Tp-C/2)/4, Tp/8))                       # Lemma W' (y_i <= tau)
    s.append(1-th)
    if s[-1]<=0: return min(s)
    s.append((1-th)*sq(C/Tp)-(sq(T/sig)/2+1/(2*sq(T*k))))
    s.append((1-th)*sq(C*k/Tp)-1)
    return min(s)
def slack_XV(C,T,n,B,new=True,old=True):
    sq=B.sqrt; one=B.one
    sig,_,k=params(C,n,B); sig=one*sig; k=one*k; nn=one*n
    eta=1/sig+1/(T*k)
    c1=[]
    if old:
        mu=4/(C*k); eps=max(sq(mu),mu); epsv=max(2/C*mu,(1+2/C)*sq(mu)-1); eh=max(eps,epsv)
        c1.append(min(T-(1+eh)*C/2, 1-(1/T-(1+eh)*C/(4*T*T)+(1+eh)*(1+eta)**2/C)))
    if new:
        u=B.cbrt((1+1/sig)**2/(C*C*nn)); w=B.cbrt((1+1/sig)/(C*nn*nn))
        c1.append(1-(1/T+u+w/T+lam(C,B)*(1+eta)**2))
    s=[max(c1), T-1]
    T2=T-C/2+1/k; s.append(T2)
    if T2<=0: return min(s)
    T2p=T2*(1+1/sig); T3=T+T2/sig+1/k; th=T3/(2*C)
    if TAU2: th=min(th, max((T3+1-C/2)/4, (T3+1)/8))                 # Lemma W' (y_i <= tau)
    ka=1-th; s.append(ka)
    if ka<=0: return min(s)
    s.append(ka*sq(C/T2p)-(sq(T2/sig)/2+3/(2*sq(T2*k))))
    s.append(ka*sq(C*k/T2p)-2)
    return min(s)
# ---- side conditions (exact Fractions) ----
def sideV1(C,n):
    return n>=8 and 3*C>=4 and 21*C*n*n>=32*n*n+80*n and 2*C*n*n>=(n+5)*(2*n-1) and C*n*n>(n+1)**2
def sideV2(C,n):
    M=C*n*n
    return (n>=8 and 3*M>=4*n*n and 3125*M>=4096*n*n and 21*M>=16*n*n+2000*n and 7*M>=5*n*n+1095*n
            and 3*M>=4*n*n+28*n and 2*M>=(n+5)*(2*n-1) and M>(n+1)**2)
def bins(A,C):
    rho=F(A,A-1); B=1
    while rho**B*C<4: B+=1
    return B
def sideV3A(C,n,A):
    if not (n>=8 and 2*C*n*n>=(n+5)*(2*n-1) and C*n*n>(n+1)**2): return False
    if not (F(A+1)*C/4>2 and F(A+1)*C*n/4-F(A*(A+1),2)>=2*n-1): return False   # tail m >= m1
    B=bins(A,C); m1=B*(A-1)+1
    for m in range(2,m1):
        need=n+F(m*(m+1),2)-1
        if C>1 and C*n-3>=need: continue                    # two values
        ok=False
        for K in range(2,min(A,-(-m//B))+1):
            cK=K-F(K*(K-1),2*A)
            if C*cK/2>1 and C*n*cK/2-F(K*(K+1),2)>=need: ok=True; break
        if not ok: return False
    return True
def sideV3(C,n,As=range(2,41)):
    for A in As:
        if sideV3A(C,n,A): return A
    return None
def side(C,n): return sideV1(C,n) or sideV2(C,n) or (sideV3(C,n) is not None)
def findT(f,C,n,B,marg,**kw):
    for i in GRID:
        T=C*i/4000
        if f(C,T,n,B,**kw)>marg: return i
    return None
def okf(Cf,Cfr,n):
    if not side(Cfr,n): return False
    return findT(slack_X,Cf,n,FL,1e-9) is not None and findT(slack_XV,Cf,n,FL,1e-9) is not None
def n0float(Cf,Cfr):
    hi=8
    while not okf(Cf,Cfr,hi): hi*=2
    lo=hi//2 if hi>8 else 7
    while hi-lo>1:
        mid=(lo+hi)//2
        if okf(Cf,Cfr,mid): hi=mid
        else: lo=mid
    return hi
def okdec_full(Cd,Cfr,n):
    if not side(Cfr,n): return False
    return findT(slack_X,Cd,n,DC,0) is not None and findT(slack_XV,Cd,n,DC,0) is not None
def which_side(Cfr,n):
    return 'V1' if sideV1(Cfr,n) else 'V2' if sideV2(Cfr,n) else 'V3(A=%s)'%sideV3(Cfr,n)
def nside(Cfr):
    hi=8
    while not side(Cfr,hi): hi*=2
    lo=7
    while hi-lo>1:
        mid=(lo+hi)//2
        if side(Cfr,mid): hi=mid
        else: lo=mid
    return hi
if __name__=="__main__":
    for Cs_ in sys.argv[1].split(','):
        Cd=D(Cs_); Cf=float(Cs_); Cfr=F(Cs_)
        n0=n0float(Cf,Cfr)
        while okdec_full(Cd,Cfr,n0-1): n0-=1          # float margin may overshoot; settle n0 in Decimal
        i1=findT(slack_X,Cd,n0,DC,0); i2=findT(slack_XV,Cd,n0,DC,0)
        T1d=Cd*i1/4000; Td=Cd*i2/4000
        s1=slack_X(Cd,T1d,n0,DC); s2=slack_XV(Cd,Td,n0,DC)
        # which Case-1 form is used at n0
        n1x=slack_X(Cd,T1d,n0,DC,old=False)>0; n1v=slack_XV(Cd,Td,n0,DC,old=False)>0
        fails=not okdec_full(Cd,Cfr,n0-1)
        spots=(n0+1,n0+2,n0+7,2*n0,3*n0+1,10*n0,97*n0+3)
        mono=all(side(Cfr,m) and slack_X(Cd,T1d,m,DC)>0 and slack_XV(Cd,Td,m,DC)>0 for m in spots)
        print(f"C {Cs_} n0 {n0} side {which_side(Cfr,n0)} i1={i1} T1={float(T1d):.5f} (X slack {float(s1):.3e}, newCase1 {n1x}) "
              f"i2={i2} T={float(Td):.5f} (XV slack {float(s2):.3e}, newCase1 {n1v}) dec-pass:{s1>0 and s2>0 and side(Cfr,n0)} "
              f"n0-1 fails(Decimal,full grid):{fails} spot-monotone:{mono} | side alone from n={nside(Cfr)}",flush=True)
