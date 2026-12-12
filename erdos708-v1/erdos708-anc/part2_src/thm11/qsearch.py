import sys, itertools
from fractions import Fraction as F
from math import gcd
def lcm(a,b): return a*b//gcd(a,b)
def dens(V):
    tot=F(0)
    for r in range(1,len(V)+1):
        for S in itertools.combinations(V,r):
            l=1
            for x in S: l=lcm(l,x)
            tot+= F(1,l) if r%2 else -F(1,l)
    return tot
def bonf2(V):
    return sum(F(1,v) for v in V)-sum(F(1,lcm(a,b)) for a,b in itertools.combinations(V,2))
K=int(sys.argv[1]); N=int(sys.argv[2]); rho=F(sys.argv[3])
best=[]
for top in range(2,N+1):
    lo=top/rho
    cands=[x for x in range(1,top) if x>lo and top%x!=0]
    for S in itertools.combinations(cands,K-1):
        V=list(S)+[top]
        ok=all(b%a for a,b in itertools.combinations(sorted(V),2))
        if not ok: continue
        e=dens(V)*top
        best.append((e,tuple(V)))
best.sort()
for e,V in best[:12]: print(float(e),e,V, float(bonf2(V)*max(V)))
