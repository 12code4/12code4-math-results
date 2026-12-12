# Referee: Prop V8, case 3 <= m <= 77, l = |V_low| >= 2, written from hall11 notes section 3 (not from side8.py).
# Exact Fractions, M = n^2, k = k* = min(2n, n + l(l+1)/2). Need |U| >= k; each option gives |U| > X, so X >= k-1 suffices.
import sys
from fractions import Fraction as F
from math import ceil
def bins(ratio_sq, A):  # least b with (A/(A-1))^b >= ratio_sq
    r=F(A,A-1); p=F(1); b=0
    while p<ratio_sq: p*=r; b+=1
    return max(b,1)
def ok(n,m,l):
    M=n*n; k=min(2*n,n+l*(l+1)//2)
    if 2*M>=(k-1)*(k+2): return 'pair'
    if l>=3 and k*k<=3*M and 21*M>=8*k*(k+5): return 'triple'
    for A in range(2,41):
        b=bins(F(k*k,M),A)
        for K in range(2,min(A,ceil(F(l,b)))+1):
            if F(M,k)*(K-F(K*(K-1),2*A))-F(K*(K+1),2)>=k-1: return 'IAlow'
        B=bins(F(4*n*n,M),A)
        for K in range(2,min(A,ceil(F(m,B)))+1):
            if F(M,2*n)*(K-F(K*(K-1),2*A))-F(K*(K+1),2)>=k-1: return 'IAall'
    return None
for n in map(int,sys.argv[1:]):
    bad=[(m,l) for m in range(3,78) for l in range(2,m+1) if ok(n,m,l) is None]
    print(n,'failures',len(bad),bad[:5],flush=True)
