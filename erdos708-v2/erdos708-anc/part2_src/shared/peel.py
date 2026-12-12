# window-free peel certificate. own code.
import sys
from math import gcd
from gs import *
from trip import triples
def lossbound(L,us):
    us=sorted(set(us)); mins=[]
    for u in us:
        if not any(u%v==0 for v in mins): mins.append(u)
    return min(L,sum(-(-L//u) for u in mins))
def peel(M,T):
    cls={}
    for a,b in T.items(): cls.setdefault(b,[]).append(a)
    rem=set(cls); order=[]
    while rem:
        best=None
        for b in sorted(rem):
            us=[b2//gcd(b,b2) for b2 in rem if b2!=b]
            ok=True; sl=None
            for L in (M//b,M//b+1):
                s=L-lossbound(L,us)-len(cls[b])
                sl=s if sl is None else min(sl,s)
            if sl>=0: best=b; break
        if best is None: return False,rem,cls
        rem.discard(best); order.append(best)
    return True,order,cls
if __name__=="__main__":
    spf=spf_sieve(4*10**6)
    n=int(sys.argv[1])
    for M in map(int,sys.argv[2:]):
        T=triples(M,n,spf)
        ok,x,cls=peel(M,T)
        print(n,M,"|G|",len(T),"classes",len(cls),"peel",ok, "" if ok else ("stuck core size %d, demand %d"%(len(x),sum(len(cls[b]) for b in x))),flush=True)
