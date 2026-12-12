from fractions import Fraction as F
from math import gcd
from itertools import combinations
def lcm(a,b): return a*b//gcd(a,b)
for q,N,c in [(2,300,F(2,5)),(3,150,F(20,31)),(4,60,F(6,7))]:
    best=None; eq=[]
    for V in combinations(range(2,N+1),q):
        if any(b%a==0 for a,b in combinations(V,2)): continue
        lhs=2*sum(F(1,lcm(a,b)) for a,b in combinations(V,2)); rhs=sum(F(1,v) for v in V)
        r=lhs/rhs
        if best is None or r>best[0]: best=(r,V)
        if r==c:
            g=V[0]; 
            for v in V: g=gcd(g,v)
            eq.append(tuple(v//g for v in V))
    print(q,N,'max ratio',best,'claimed',c,'ok',best[0]<=c,'equality primitive:',sorted(set(eq)))
