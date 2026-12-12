import sys
from gs import *
def triples(M,n,spf,j=None):
    """all a in GS(M;2n-2) with beta_a > M/j  (j<=n). returns dict a->beta"""
    if j is None: j=n
    r=2*n-2; out={}
    primes=[p for p in range(2,j) if spf[p]==p]
    for q in primes:
        s=max(q, M//(j*q)+1)
        while s<j and q*s*s<=M:
            if spf[s]>=q:
                b=q*s
                for c in range(s,min(j-1,M//b)+1):
                    a=b*c
                    if a not in out and in_GS(a,M,r,spf) and beta(a,M,n,spf)==b:
                        out[a]=b
            s+=1
    return out
if __name__=="__main__":
    spf=spf_sieve(4*10**6)
    for n in map(int,sys.argv[1:]):
        for M in sorted(set([4*n*n,5*n*n,6*n*n,8*n*n,12*n*n,n**3//8,n**3//4,n**3//2])):
            if M<4*n*n: continue
            T=triples(M,n,spf)
            # rank counts
            worst=None
            for j in range(2,n+1):
                N=sum(1 for a,b in T.items() if b*j>M)
                if N>=j and worst is None: worst=(j,N)
            nb=len(set(T.values()))
            print(n,M,"M/n^2=%.1f"%(M/n/n),"|G_n|",len(T),"distinct beta",nb,"first rank failure (j,N_j):",worst,flush=True)
