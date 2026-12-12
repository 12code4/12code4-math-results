# Referee: counting conditions of Theorem 9 (hall12 notes section 3), written from the notes, exact integers/Fractions,
# at M = n^2 - floor(n^{3/2}/K). Usage: python3 ref9_count_referee.py K nlo nhi [m3lo m3hi]
import sys
from fractions import Fraction as F
from math import isqrt, ceil
def bins(ratio, A):
    r=F(A,A-1); p=F(1); b=0
    while p<ratio: p*=r; b+=1
    return max(b,1)
def m3_ok(n,M):
    if not (3*M>=2*n*(n+1) and 21*M>=16*n*(n+6) and F(9*M,4*n)-36>=2*n-1): return False
    if (F(8,7))**11 < F(4*n*n,M): return False
    for m in range(3,78):
        for l in range(2,m+1):
            k=min(2*n,n+l*(l+1)//2)
            if 2*M>=(k-1)*(k+2): continue
            if l>=3 and k*k<=3*M and 21*M>=8*k*(k+5): continue
            good=False
            for A in range(2,41):
                b=bins(F(k*k,M),A)
                if any(F(M,k)*(K-F(K*(K-1),2*A))-F(K*(K+1),2)>=k-1 for K in range(2,min(A,ceil(F(l,b)))+1)): good=True; break
                B=bins(F(4*n*n,M),A)
                if any(F(M,2*n)*(K-F(K*(K-1),2*A))-F(K*(K+1),2)>=k-1 for K in range(2,min(A,ceil(F(m,B)))+1)): good=True; break
            if not good: return False
    return True
def cheap_ok(n,M):
    if not (100*M>=92*n*n and 3*M>=2*n*n and M*M>=32*n*(2*n-1)**2 and M**3>=(2*n)**3*(2*n-1)**2): return False
    e1=n-isqrt(M)
    if (2*e1+1)**2*(n+1)>M: return False
    q=2*M//(2*n-1); ec=n-1-q; ea=n+1-q
    if ec>=0 and (2*ec+1)**2*n>M: return False
    if (6*ea+7)**2*n>M: return False
    if not (isqrt(M)+F(M,2*(2*n-1))-3>=n+2 and 2*M>=(n+3)**2): return False
    return True
K=int(sys.argv[1]); lo,hi=int(sys.argv[2]),int(sys.argv[3])
Mf=lambda n: n*n-isqrt(n**3//(K*K))
fails=[n for n in range(lo,hi+1) if not cheap_ok(n,Mf(n))]
print('K',K,'cheap: last failure in',[lo,hi],max(fails) if fails else None,flush=True)
if len(sys.argv)>4:
    a,b=int(sys.argv[4]),int(sys.argv[5])
    f3=[n for n in range(a,b+1) if not m3_ok(n,Mf(n))]
    print('K',K,'m>=3: last failure in',[a,b],max(f3) if f3 else None,'count',len(f3),flush=True)
