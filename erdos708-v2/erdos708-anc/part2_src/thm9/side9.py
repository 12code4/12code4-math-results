# hall12: counting conditions of Theorem 9 (M >= n^2 - n^{3/2}/K), exact integers / Fractions, evaluated at the
# least admissible M = n^2 - Delta_n, Delta_n = floor(n^{3/2}/K) (every condition is increasing in M).
# usage: side9.py K lo hi   -> first n from which all of [n, hi] pass, last failure, and the failing parts.
import sys
from fractions import Fraction as F
from math import isqrt
def Delta(n,K): return isqrt(n**3//(K*K)) if isinstance(K,int) else int(F(n**3)/(K*K)**1)  # floor(n^1.5/K)
def DeltaF(n,K):                     # floor(sqrt(n^3/K^2)) for Fraction K
    x=F(n**3)/(K*K); return isqrt(x.numerator//x.denominator)
def cK(K,A): return K-F(K*(K-1),2*A)
def bins(rho,A):
    B=0
    while F(A,A-1)**B<rho: B+=1
    return B
def parts_cheap(n,K):
    Kf=F(K); Dl=DeltaF(n,Kf); M=n*n-Dl
    c={}
    c['M>0.92n2']=F(8,7)**11*M>=4*n*n and 3*M>=2*n*n            # bins of ratio 8/7 cover (tau,2n); w>=3v impossible (3M>=2n^2)
    c['S1']=M*M>=2*n*(2*n-1)**2
    c['Ch']=M**3>=(2*n)**3*(2*n-1)**2
    c['P2']=M*M>=32*n*(2*n-1)**2
    r=isqrt(M)
    # single modulus, k <= n+1, |N(P)\S(v)| <= e1 = n - floor(sqrt M); need (2 e1 + 1)^2 <= M/(n+1)
    e1=n-r; c['one_v2leM']=(2*e1+1)**2*(n+1)<=M
    # m=2, D=0, chain w=2v: |U_V| >= floor(2M/(2n-1)), k <= n: e = n-1-floor(2M/(2n-1)); single modulus, s^2 > M/n
    q=(2*M)//(2*n-1)
    ec=n-1-q; c['m2_chain']=(2*max(ec,0)+1)**2*n<=M
    # m=2, D=0, non-chain: |U_V| >= q-2, e = n+1-q; two moduli: misses >= (L-7)/6, need L >= 6e+8, s^2 > M/n
    ea=n+1-q; c['m2_nonchain']=(6*max(ea,0)+7)**2*n<=M
    # m=2, D>=1, non-chain: |U_V| > sqrt(M) + M/(2(2n-1)) - 3 >= n+2 needed (k <= n+3)
    c['m2_D_nonchain']=r+F(M,2*(2*n-1))-3>=n+2
    # m=2, D>=1, chain: 2M >= (n+3)^2 forces D=1; then as one_v2leM
    c['m2_D_chain']=2*M>=(n+3)**2
    # m>=3, l<=1: k<=n+1, (M/k,2n) with 2n <= 3M/k ; Triple'': |N| > 21M/(16n) - 6 >= n
    c['m3_l01']=3*M>=2*n*(n+1) and 21*M>=16*n*(n+6)
    # m >= m1: Lemma I_A with A=8, B bins
    B8=bins(F(4*n*n,M),8); m1=7*B8+1
    c['mbig']=9*F(M,4*n)-36>=2*n-1
    return c,None,Dl,M
def m3ok(n,K):
    Kf=F(K); Dl=DeltaF(n,Kf); M=n*n-Dl
    B8=bins(F(4*n*n,M),8); m1=7*B8+1
    bad=None
    for m in range(3,m1):
        for l in range(2,m+1):
            k=min(2*n,n+l*(l+1)//2)
            if 2*M>=(k-1)*(k+2): continue
            if l>=3 and k*k<=3*M and 21*M>=8*k*(k+5): continue
            ok=False
            rho=F(k*k,M)
            for A in range(2,41):
                Bl=bins(rho,A); KK=min(A,-(-l//Bl)) if Bl>0 else min(A,l)
                if any(F(M,k)*cK(j,A)-F(j*(j+1),2)>k-1 for j in range(2,KK+1)): ok=True; break
            if not ok:
                for A in range(2,41):
                    B=bins(F(4*n*n,M),A); KK=min(A,-(-m//B))
                    if any(F(M,2*n)*cK(j,A)-F(j*(j+1),2)>k-1 for j in range(2,KK+1)): ok=True; break
            if not ok: bad=(m,l); break
        if bad: break
    return bad is None
def allok(n,K):
    c,b,_,_=parts_cheap(n,K); return all(c.values()) and m3ok(n,K)
if __name__=="__main__":
    K=F(sys.argv[1]); lo,hi=int(sys.argv[2]),int(sys.argv[3])
    first=None; last=None
    for n in range(lo,hi+1):
        ok=allok(n,K)
        if ok and first is None: first=n
        if not ok: last=n; first=None
    print("K",K,"range",lo,hi,"all ok from",first,"last fail",last,flush=True)
    if last is not None:
        c,b,Dl,M=parts_cheap(last,K); print(" at",last,"Delta",Dl,"M",M,"failing:",[x for x,v in c.items() if not v],"bad (m,l)",b)
