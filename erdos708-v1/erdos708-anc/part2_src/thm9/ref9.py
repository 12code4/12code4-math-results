# hall12: second, independently written checker for Theorem 9's counting conditions (from notes section 3,
# not from side9.py).  Decimal(60) for real quantities with explicit floors/ceilings, integers for the m>=3 loop.
# usage: ref9.py K n [n ...]   (K rational, e.g. 10 or 13/2)
import sys
from decimal import Decimal as D, getcontext, ROUND_FLOOR, ROUND_CEILING
from fractions import Fraction as F
from math import isqrt
getcontext().prec=60
def fl(x): return int(x.to_integral_value(rounding=ROUND_FLOOR))
def ce(x): return int(x.to_integral_value(rounding=ROUND_CEILING))
def check(n,K):
    Kd=D(K.numerator)/D(K.denominator)
    Dl=fl(D(n)**D('1.5')/Kd)          # Delta_n = floor(n^{3/2}/K)
    M=n*n-Dl; Md=D(M); nd=D(n)
    out={}
    # one value with v^2 <= M (also m=2, D>=1, chain): |N(P) \ S(v)| <= n - floor(sqrt M); big beta has >= ceil(s/2)... misses >= floor(L/2), L >= s > sqrt(M/(n+1))
    e=n-fl(Md.sqrt()); smin=fl((Md/(nd+1)).sqrt())+1
    out['one']= smin//2 >= e+1
    q=fl(2*Md/(2*nd-1)); smin_n=fl((Md/nd).sqrt())+1
    out['chain']= smin_n//2 >= (n-1-q)+1
    ea=n+1-q                          # |U_V| > 2M/(2n-1) - 3  =>  |U_V| >= q - 2
    out['nonchain']= ce((D(smin_n)-7)/6) >= ea+1      # misses >= (L-7)/6 >= (s-7)/6
    out['Dnonchain']= Md.sqrt()+Md/(2*(2*nd-1))-3 >= nd+2
    out['Dchain']= 2*M >= (n+3)**2
    out['S1Ch P2']= M*M>=2*n*(2*n-1)**2 and M**3>=8*n**3*(2*n-1)**2 and M*M>=32*n*(2*n-1)**2
    out['bins/3v']= 3*M>=2*n*n and 8**11*M>=4*n*n*7**11
    out['l01']= 3*M>=2*n*(n+1) and D(21)*Md/(16*nd)-6>=nd
    out['mbig']= D(9)*Md/(4*nd)-36>=2*nd-1
    ok3=True; bad=None
    for l in range(2,78):            # worst m for given l is m = 77 only through the I_A-all option, where larger m helps;
        k=min(2*n,n+l*(l+1)//2)       # so test each l with m = l (fewest values in (tau,2n))
        if 2*M>=(k-1)*(k+2): continue
        if l>=3 and k*k<=3*M and 21*M>=8*k*(k+5): continue
        good=False
        for A in range(2,41):
            b=0
            while A**b*M<(A-1)**b*k*k: b+=1
            for KK in range(2,min(A,-(-l//max(b,1)))+1):
                if M*(2*A*KK-KK*(KK-1))>2*A*k*(k-1)+A*k*KK*(KK+1): good=True; break
            if good: break
            b=0
            while A**b*M<(A-1)**b*4*n*n: b+=1
            for KK in range(2,min(A,-(-l//b))+1):
                if M*(2*A*KK-KK*(KK-1))>4*A*n*(k-1)+2*A*n*KK*(KK+1): good=True; break
            if good: break
        if not good: ok3=False; bad=l; break
    out['m3']=ok3
    return all(out.values()),[x for x,v in out.items() if not v],bad
K=F(sys.argv[1])
for a in sys.argv[2:]:
    n=int(a); print(K,n,check(n,K),flush=True)
