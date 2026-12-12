# Referee checks for Theorem 12 (hall15): (1) brute-force min of max(W)*E(W) over K-antichains, own code;
# (2) Prop D4 thresholds from (J8)/(Q4) as stated, 60-digit Decimal, T grid 3.00..6.00.
import sys, math, itertools
from fractions import Fraction as Fr
from decimal import Decimal as D, getcontext
getcontext().prec=60
def E(W):
    tot=Fr(0)
    for r in range(1,len(W)+1):
        for S in itertools.combinations(W,r):
            l=1
            for x in S: l=l*x//math.gcd(l,x)
            tot+=Fr((-1)**(r+1),l)
    return tot
def minF(K,N):
    best=None
    for top in range(2,N+1):
        cand=[d for d in range(2,top) if top%d and True]
        def rec(chosen,start):
            nonlocal best
            if len(chosen)==K-1:
                W=chosen+[top]; F=top*E(W)
                if best is None or F<best[0]: best=(F,W)
                return
            for i in range(start,len(cand)):
                d=cand[i]
                if all(d%c and c%d for c in chosen): rec(chosen+[d],i+1)
        rec([],0)
    return best
def R4(c,n,T):
    n=D(n); M=c*n*n; tau=M/(2*n); kmax=n+1; kmin=M/(2*n-1); Lmin=4*(M/(2*n-1)-1)
    sig=(M/kmax).sqrt(); om=((1+1/sig)/M)**(D(1)/3)
    J=1/T+4/(T*T)+kmax*om*om+7*om/T+12/(T*T*kmin)+(kmax/(2*n))*(1+1/sig+4/(T*kmin))**2
    if not J<1: return False
    Yh=(T*kmax-Lmin)*(1+1/sig)
    th=tau*(Yh-tau)/(2*M) if Yh>=2*tau else Yh*Yh/(8*M)
    if not th<1: return False
    return 8*(Yh/sig.sqrt()+Yh.sqrt())<=(1-th)*D(8)/35*M.sqrt()
def first(c,n): return next((i for i in range(300,601) if R4(c,n,D(i)/100)),None)
mode=sys.argv[1]
if mode=='min':
    K=int(sys.argv[2]); N=int(sys.argv[3]); F,W=minF(K,N); print('K',K,'max<=',N,'min F',F,float(F),'at',W)
else:
    for a in sys.argv[2:]:
        cs,n=a.split(':'); f=Fr(cs); c=D(f.numerator)/D(f.denominator); n=int(n)
        print('D4',cs,n,'pass T index',first(c,n),'| n-1:',first(c,n-1),flush=True)
