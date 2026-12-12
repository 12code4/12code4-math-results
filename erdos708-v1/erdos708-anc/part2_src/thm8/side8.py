# hall11: side conditions of Prop V8 (several small values at M >= n^2), exact Fractions, evaluated at M = n^2
# (every condition is increasing in M).  Prints the least n from which all hold (checked on a range).
import sys
from fractions import Fraction as F
from math import ceil, log
A8=8; B8=11; M1=B8*(A8-1)+1          # Prop V''' bins at C=1: (8/7)^11 >= 4, m1 = 78
assert F(8,7)**11>=4 and F(8,7)**10<4
def cK(K,A): return K-F(K*(K-1),2*A)
def bins(rho,A):                      # least B with (A/(A-1))^B >= rho
    B=0
    while F(A,A-1)**B<rho: B+=1
    return B
def low_ok(n,m,l):                    # case m>=3, l=|V_low|>=2, worst k
    M=n*n; k=min(2*n, n+l*(l+1)//2)
    if 2*M>=(k-1)*(k+2): return 'pair'
    if l>=3 and k*k<=3*M and 21*M>=8*k*(k+5): return 'triple'
    rho=F(k*k,M)
    for A in range(2,41):
        Bl=bins(rho,A); K=min(A,-(-l//Bl)) if Bl>0 else min(A,l)
        for KK in range(2,K+1):
            if F(M,k)*cK(KK,A)-F(KK*(KK+1),2)>k-1: return 'IA-low(A=%d,K=%d)'%(A,KK)
    # bins of (tau,2n) on all m values (Prop V''' style, union > M/(2n) c_K - K(K+1)/2)
    for A in range(2,41):
        B=bins(F(4*n*n,M),A); K=min(A,-(-m//B))
        for KK in range(2,K+1):
            if F(M,2*n)*cK(KK,A)-F(KK*(KK+1),2)>k-1: return 'IA-all(A=%d,K=%d)'%(A,KK)
    return None
def side8(n,verbose=False):
    M=n*n
    c={}
    c['S1']=M*M>=2*n*(2*n-1)**2
    c['Ch']=M**3>=(2*n)**3*(2*n-1)**2
    c['P2']=c['Ch'] and M*M>=32*n*(2*n-1)**2
    c['m2_Dpos']=n>=24 and (n+3)**2<2*n*n                 # D>=1 subcases of m=2
    c['m2_dens']=n*n>18*18*(n+1)                            # s_i >= 19 when k <= n+1
    c['m3_l01']=3*M>=2*n*(n+1) and F(21*M,16*n)-6>=n       # Triple'' with k <= n+1
    c['mbig']=(A8+1)*F(M,4*n)-F(A8*(A8+1),2)>=2*n-1         # Lemma I_A, m >= 78
    bad=[]
    for m in range(3,M1):
        for l in range(2,m+1):
            if low_ok(n,m,l) is None: bad.append((m,l)); break
        if bad: break
    c['m3_l2']=not bad
    if verbose: return c,bad
    return all(c.values())
if __name__=="__main__":
    lo,hi=int(sys.argv[1]),int(sys.argv[2])
    first=None; last_fail=None
    for n in range(lo,hi+1):
        ok=side8(n)
        if ok and first is None: first=n
        if not ok: last_fail=n
    print("range",lo,hi,"first ok",first,"last fail",last_fail)
    if last_fail is not None: print(side8(last_fail,True))
