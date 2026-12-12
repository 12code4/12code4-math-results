# hall10: shared GS data builder (imports lab gscore read-only)
import sys, math
from fractions import Fraction as F
sys.path.insert(0,'..')
from gscore import gs_list, is_gs, primes_upto, factor, divisors
def build(n,M):
    r=2*n-2; ps=primes_upto(r); tau=F(M,2*n); G=gs_list(M,r)
    elems=[]   # (a, tuple of small hard pieces (with multiplicity), beta, c, bigflag)
    for a in G:
        b=min(d for d in divisors(factor(a,ps)) if d>tau); c=a//b
        hs=tuple(x for x in (b,c) if x>tau)
        sm=tuple(x for x in hs if x<2*n)
        elems.append((a,sm,b,c))
    return tau,G,elems
def gs_Ms(n,LO,HI,nM):
    r=2*n-2; ps=primes_upto(r)
    Ms=[M for M in range(math.ceil(LO*n*n),math.ceil(HI*n*n)) if is_gs(M,M,r,ps)]
    if not Ms: return []
    return sorted(set(Ms[(len(Ms)-1)*i//max(1,nM-1)] for i in range(nM)))
def demand(V,elems,n):
    """exact max over A subset GS, |A|<=n, of the number of hard-piece instances with value in V"""
    Vs=set(V); d2=0; e1=0
    for a,sm,b,c in elems:
        k=sum(1 for x in sm if x in Vs)
        if k==2: d2+=1
        elif k==1: e1+=1
    t2=min(n,d2); return 2*t2+min(n-t2,e1), d2, e1
def minunion(V,M,cap=60000):
    """min over windows [x+1,x+M] of |union of multiples of V|; exact if lcm(V)<=cap (else min over x<cap)"""
    L=1
    for v in V:
        L=math.lcm(L,v)
        if L>cap: break
    X=min(L,cap); N=X+M+1
    bm=bytearray(N)
    for v in V:
        bm[v::v]=b'\x01'*len(range(v,N,v))
    s=sum(bm[1:M+1]); best=s; arg=0
    for x in range(1,X):
        s+=bm[x+M]-bm[x]
        if s<best: best=s; arg=x
    return best, L<=cap, arg
import numpy as np
def minunion_np(V,M,cap=200000):
    L=1
    for v in V:
        L=math.lcm(L,v)
        if L>cap: break
    X=min(L,cap); N=X+M+1
    bm=np.zeros(N,dtype=np.int32)
    for v in V: bm[v::v]=1
    cs=np.concatenate(([0],np.cumsum(bm)))
    w=cs[np.arange(1,X+1)+M]-cs[np.arange(1,X+1)]   # window [x+1, x+M] for x=0..X-1  -> cs[x+M+1]-cs[x+1]
    return int(w.min()), L<=cap
