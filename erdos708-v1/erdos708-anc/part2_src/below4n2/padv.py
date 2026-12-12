# Adversarial search: n-sets minimizing the per-set Lemma P peel score (score<0 <=> certificate fails). own code.
import sys, random, time
from math import gcd
sys.path.insert(0,'../shared'); sys.path.insert(0,'..')
from peel import lossbound
from gscore import gs_list
from tri import beta
def score(M,T):
    cls={}
    for a,b in T.items(): cls.setdefault(b,[]).append(a)
    rem=set(cls); worst=10**9
    while rem:
        bs=None; bsl=None
        for b in rem:
            us=[b2//gcd(b,b2) for b2 in rem if b2!=b]
            sl=min(L-lossbound(L,us)-len(cls[b]) for L in (M//b,M//b+1))
            if bsl is None or sl>bsl: bs,bsl=b,sl
        worst=min(worst,bsl)
        if bsl<0: return bsl
        rem.discard(bs)
    return worst
def bigT(A,M,n,P):
    tau=M/(2*n); T={}
    for a in A:
        b,c=P[a]
        if b>tau: T[(a,0)]=b
        if c>tau: T[(a,1)]=c
    return T
def search(n,M,iters,rnd):
    G=gs_list(M,2*n-2); others=[a for a in G if a!=M]
    P={}
    for a in G: b=beta(a,M,n); P[a]=(b,a//b)
    A=rnd.sample(others,n-1); cur=score(M,bigT(A+[M],M,n,P))
    for it in range(iters):
        i=rnd.randrange(n-1); new=rnd.choice(others)
        if new in A: continue
        B=A[:]; B[i]=new; s=score(M,bigT(B+[M],M,n,P))
        if s<=cur: A,cur=B,s
        if cur<0: break
    return cur, sorted(A+[M])
def main(n, lo, hi, nM, iters, seed):
    rnd=random.Random(seed); r=2*n-2; t=time.time()
    feas=[M for M in range(int(lo*n*n),int(hi*n*n)) if (lambda G: M in G and len(G)>=n)(gs_list(M,r))] if n<=30 else None
    if feas is None:
        feas=[]
        while len(feas)<nM:
            M=rnd.randrange(int(lo*n*n),int(hi*n*n)); G=gs_list(M,r)
            if M in G and len(G)>=n: feas.append(M)
    Ms=sorted(rnd.sample(feas,min(nM,len(feas))))
    fails=[]
    for M in Ms:
        s,A=search(n,M,iters,rnd)
        if s<0: fails.append(M); print(f"  FAIL n={n} M={M} ({M/n/n:.2f}n^2) set={A}",flush=True)
    print(f"n={n} M/n^2 in [{lo},{hi}): {len(Ms)} M, fails {len(fails)} at {[round(m/n/n,2) for m in fails]} ({time.time()-t:.0f}s)",flush=True)
if __name__=='__main__':
    a=sys.argv; main(int(a[1]),float(a[2]),float(a[3]),int(a[4]),int(a[5]),int(a[6]))
