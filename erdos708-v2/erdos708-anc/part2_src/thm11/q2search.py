import sys, itertools
from fractions import Fraction as F
from math import gcd
def lcm(a,b): return a*b//gcd(a,b)
K=int(sys.argv[1]); N=int(sys.argv[2]); rho=F(sys.argv[3])
best=[]
for top in range(2,N+1):
    lo=top/rho
    cands=[x for x in range(1,top) if x>lo and top%x!=0]
    for S in itertools.combinations(cands,K-1):
        V=sorted(list(S)+[top])
        if any(b%a==0 for a,b in itertools.combinations(V,2)): continue
        if gcd(*V)!=1: continue
        e=sum(F(top,v) for v in V)-sum(F(top,lcm(a,b)) for a,b in itertools.combinations(V,2))
        best.append((e,tuple(V)))
best.sort()
for e,V in best[:15]: print(float(e),e,V)
