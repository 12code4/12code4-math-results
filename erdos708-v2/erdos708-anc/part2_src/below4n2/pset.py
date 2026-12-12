# Per-set Lemma P certificate on big pieces (> tau = M/2n) of gap-smooth n-sets, M < 4n^2. own code.
import sys, random, time
sys.path.insert(0,'../shared'); sys.path.insert(0,'..')
from peel import peel
from gscore import gs_list
from tri import beta
def bigT(A,M,n):
    tau=M/(2*n); T={}
    for a in A:
        b=beta(a,M,n); c=a//b
        if b>tau: T[(a,0)]=b
        if c>tau: T[(a,1)]=c
    return T
def cert(A,M,n): return peel(M,bigT(A,M,n))[0]
def run(n, nsets, stride):
    r=2*n-2; t=time.time(); res=[]
    for M in range(int(3.4*n), 4*n*n, stride):
        G=gs_list(M,r)
        if M not in G or len(G)<n: continue
        rnd=random.Random(M); others=[a for a in G if a!=M]; tau=M/(2*n)
        Bv={a:beta(a,M,n) for a in G}
        nb=lambda a:(Bv[a]>tau)+(a//Bv[a]>tau)
        sets=[[M]+sorted(others,key=lambda a:-Bv[a])[:n-1],[M]+sorted(others,key=lambda a:(-nb(a),-Bv[a]))[:n-1]]
        # concentrated on least prime of beta
        from collections import defaultdict
        byq=defaultdict(list)
        for a in others:
            b=Bv[a]; q=min(p for p in range(2,b+1) if b%p==0); byq[q].append(a)
        for q,L in byq.items():
            if len(L)>=n-1: sets.append([M]+sorted(L,key=lambda a:-Bv[a])[:n-1])
        sets+=[[M]+rnd.sample(others,n-1) for _ in range(nsets)]
        f=sum(not cert(A,M,n) for A in sets)
        res.append((M,len(sets),f))
    bad=[x for x in res if x[2]]
    print(f"n={n}: feasible M tested {len(res)}, M with a failing set {len(bad)}; failing M/n^2: {[round(x[0]/n/n,2) for x in bad][-12:]} largest failing M={bad[-1][0] if bad else None} ({time.time()-t:.0f}s)",flush=True)
if __name__=='__main__':
    run(int(sys.argv[1]), int(sys.argv[2]), int(sys.argv[3]))
