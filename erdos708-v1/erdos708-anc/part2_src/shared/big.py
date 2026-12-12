import sys,time
from math import gcd
from gs import *
from trip import triples
from peel import peel,lossbound
spf=spf_sieve(8*10**6)
def fixed(M,cls,order):
    # order: earlier first. returns min slack and min slack/N
    ms=None; mr=None
    for i,b in enumerate(order):
        us=[b2//gcd(b,b2) for b2 in order[:i]]
        for L in (M//b,M//b+1):
            s=L-lossbound(L,us)-len(cls[b])
            if ms is None or s<ms: ms=s
            r=s/L
            if mr is None or r<mr: mr=r
    return ms,round(mr,3)
n=int(sys.argv[1])
for M in map(int,sys.argv[2:]):
    t=time.time(); T=triples(M,n,spf)
    ok,x,cls=peel(M,T)
    bs=sorted(cls)
    dens=max(len(cls[b])/(M//b) for b in bs)
    print("n",n,"M",M,"|G|",len(T),"classes",len(cls),"adaptive peel",ok,"| order beta-decreasing (min slack, min slack/L):",fixed(M,cls,bs[::-1]),"| beta-increasing:",fixed(M,cls,bs),"| max mu/N %.3f"%dens,"time %.0fs"%(time.time()-t),flush=True)
