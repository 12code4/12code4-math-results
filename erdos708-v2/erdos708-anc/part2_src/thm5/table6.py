# n0(C) for Theorem 5 (hall7). Two independent split points: T1 for Prop X'''' (beta's only), T for Prop XV' (one v + beta's).
# Search in floats on the grid T = C*i/4000 (i=2000..12000), then every reported n0 is re-verified in 60-digit Decimal
# (strict inequalities, no margin), n0-1 is re-checked to fail on the whole grid in Decimal, and min slack is printed.
import sys, math
from decimal import Decimal as D, getcontext
getcontext().prec=60
GRID=range(2000,12001)
class FL:  # float backend
    sqrt=staticmethod(math.sqrt); one=1.0
    @staticmethod
    def num(x): return float(x)
class DC:
    sqrt=staticmethod(lambda x: D(x).sqrt()); one=D(1)
    @staticmethod
    def num(x): return D(str(x)) if not isinstance(x,D) else x
def isqrt_floor_dec(x):
    s=int(x.sqrt())
    while D(s+1)*(s+1)<=x: s+=1
    while D(s)*s>x: s-=1
    return s
def params(C,n,B):
    if B is DC:
        sig=isqrt_floor_dec(C*n)+1
        k1=int((n*C.sqrt()/2).to_integral_value(rounding="ROUND_FLOOR"))+1
        k2=int((C*n/2).to_integral_value(rounding="ROUND_FLOOR"))+1
    else:
        sig=math.isqrt(int(C*n))+1 if False else math.floor(math.sqrt(C*n))+1
        k1=math.floor(n*math.sqrt(C)/2)+1; k2=math.floor(C*n/2)+1
    return sig,k1,k2
def phi(t): return t-1 if t>=2 else t*t/4
def slack_X4(C,T,n,B):
    """returns min slack (>0 means all conditions hold strictly) for Prop X'''' at (sigma_n,k_n,eps_n)"""
    sq=B.sqrt; one=B.one
    sig,k,_=params(C,n,B); sig=one*sig; k=one*k
    eps=max(2/sq(k),4/k)
    s=[]
    s.append(1-(1/T+(1+eps)*(1+1/sig)**2/C))                      # (J1)
    Tp=T*(1+1/sig); th=phi(Tp)/(2*C)
    s.append(1-th)                                                 # theta<1
    if s[-1]<=0: return min(s)
    s.append((1-th)*sq(C/Tp)-(sq(T/sig)/2+1/(2*sq(T*k))))           # (K1') first
    s.append((1-th)*sq(C*k/Tp)-1)                                  # (K1') second
    return min(s)
def slack_XV(C,T,n,B):
    sq=B.sqrt; one=B.one
    sig,_,k=params(C,n,B); sig=one*sig; k=one*k
    mu=4/(C*k); eps=max(sq(mu),mu); epsv=max(2/C*mu,(1+2/C)*sq(mu)-1); eh=max(eps,epsv)
    eta=1/sig+1/(T*k)
    s=[]
    s.append(T-(1+eh)*C/2)                                         # monotone range of x - b x^2
    s.append(1-(1/T-(1+eh)*C/(4*T*T)+(1+eh)*(1+eta)**2/C))         # (J1**)
    T2=T-C/2+1/k; s.append(T2)
    if T2<=0: return min(s)
    T2p=T2*(1+1/sig); T3=T+T2/sig+1/k; ka=1-T3/(2*C); s.append(ka)
    if ka<=0: return min(s)
    s.append(ka*sq(C/T2p)-(sq(T2/sig)/2+3/(2*sq(T2*k))))           # (K2'') first
    s.append(ka*sq(C*k/T2p)-2)                                     # (K2'') second
    return min(s)
def side(C,n): return n>=8 and 3*C>=4 and 21*C*n*n>=32*n*n+80*n and 2*C*n*n>=(n+5)*(2*n-1) and C*n*n>(n+1)**2   # Prop V' (sharpened Triple Lemma)
def findT(f,C,n,B,marg):
    for i in GRID:
        T=C*i/4000
        if f(C,T,n,B)>marg: return T
    return None
def okf(Cf,Cd,n):
    if not side(Cd,n): return False
    return findT(slack_X4,Cf,n,FL,1e-9) is not None and findT(slack_XV,Cf,n,FL,1e-9) is not None
def n0float(Cf,Cd):
    hi=8
    while not okf(Cf,Cd,hi): hi*=2
    lo=hi//2 if hi>8 else 7
    while hi-lo>1:
        mid=(lo+hi)//2
        if okf(Cf,Cd,mid): hi=mid
        else: lo=mid
    return hi
def okdec_full(Cd,n):
    if not side(Cd,n): return False
    return findT(slack_X4,Cd,n,DC,0) is not None and findT(slack_XV,Cd,n,DC,0) is not None
if __name__=="__main__":
    Cs=sys.argv[1].split(',')
    for Cs_ in Cs:
        Cd=D(Cs_); Cf=float(Cs_)
        n0=n0float(Cf,Cd)
        T1=findT(slack_X4,Cf,n0,FL,1e-9); T=findT(slack_XV,Cf,n0,FL,1e-9)
        # exact recheck at n0 with the float-found T's (converted to exact grid values)
        i1=round(T1*4000/Cf); i2=round(T*4000/Cf)
        T1d=Cd*i1/4000; Td=Cd*i2/4000
        s1=slack_X4(Cd,T1d,n0,DC); s2=slack_XV(Cd,Td,n0,DC)
        fails=not okdec_full(Cd,n0-1)
        spots=[m for m in (n0+1,n0+2,n0+7,2*n0,3*n0+1,10*n0,97*n0+3)]
        mono=all(side(Cd,m) and slack_X4(Cd,T1d,m,DC)>0 and slack_XV(Cd,Td,m,DC)>0 for m in spots)
        print(f"C {Cs_} n0 {n0}  T1={float(T1d):.5f} (X4 slack {float(s1):.3e})  T={float(Td):.5f} (XV slack {float(s2):.3e})  dec-pass:{s1>0 and s2>0 and side(Cd,n0)}  n0-1 fails on full grid (Decimal): {fails}  same-T spot-monotone: {mono}",flush=True)
