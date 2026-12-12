# Check of Lemma I (hall8): K <= 5 distinct integers v1<...<vK with vK < (5/4) v1, all < 2n:
#   (a) for i<j: v_i/gcd(v_i,v_j) >= 5  (so lcm >= 5 v_j)
#   (b) 2n*E2 >= K - K(K-1)/10, E2 = sum 1/v - sum_{i<j} 1/lcm   (exact rationals)
#   (c) exact union of multiples in windows of length M:  U > (M/2n)(K - K(K-1)/10) - K(K+1)/2
# Exhaustive over all K-subsets (K=4,5) of every half-open bin [tau(5/4)^j, tau(5/4)^(j+1)) inside (tau,2n),
# for n = 8..40 (step 2), 50, 64 and C in a set of values; windows: aligned and random.
import sys, math, random, itertools
from fractions import Fraction as F
rnd=random.Random(11)
def lcm(a,b): return a*b//math.gcd(a,b)
def union(vs,X,M):
    U=set()
    for v in vs: U.update(range((X//v+1)*v,X+M+1,v))
    return len(U)
tot=0; bad=0; ut=0; ubad=0; minratio=None; minE=None; minEarg=None
for n in list(range(8,41,2))+[50,64]:
    for C in (F(4,3)+F(1,100),F(23,16),F(3,2),F(32,21)):
        M=math.ceil(C*n*n); tau=F(M,2*n)
        vals=[v for v in range(1,2*n) if v>tau]
        j=0
        while tau*F(5,4)**j<2*n:
            lo=tau*F(5,4)**j; hi=tau*F(5,4)**(j+1); j+=1
            b=[v for v in vals if lo<=v<hi]
            for K in (4,5):
                for S in itertools.combinations(b,K):
                    tot+=1
                    for i in range(K):
                        for l in range(i+1,K):
                            if S[i]//math.gcd(S[i],S[l])<5: bad+=1; print("GCD FAIL",n,C,S)
                    E=sum(F(1,v) for v in S)-sum(F(1,lcm(S[i],S[l])) for i in range(K) for l in range(i+1,K))
                    lim=K-F(K*(K-1),10)
                    if 2*n*E<lim: bad+=1; print("E FAIL",n,C,S,2*n*E)
                    if minE is None or 2*n*E/lim<minE: minE=2*n*E/lim; minEarg=(n,float(C),S)
                    if n<=40 and rnd.random()<0.05:
                        L=1
                        for v in S: L=lcm(L,v)
                        for X in (0,-1,L-1-M//2,rnd.randrange(10**9)):
                            U=union(S,X,M); ut+=1; bound=F(M,2*n)*lim-F(K*(K+1),2)
                            if not U>bound: ubad+=1; print("UNION FAIL",n,M,S,X,U,float(bound))
                            rr=F(U)/max(bound,F(1,10**9))
                            if bound>0 and (minratio is None or rr<minratio): minratio=rr
print("K-subsets (K=4,5) in bins:",tot,"failures (gcd or 2nE2):",bad)
print("min of 2nE2/(K-K(K-1)/10):",float(minE),"at",minEarg)
print("window unions:",ut,"failures",ubad,"min U/bound",float(minratio))
