import sys
from math import gcd
from fractions import Fraction as F
from functools import reduce
q=int(sys.argv[1]); S=int(sys.argv[2]); N=int(sys.argv[3])
nb={v:[w for w in range(1,N+1) if w!=v and v%w and w%v and (v+w)//gcd(v,w)<S] for v in range(1,N+1)}
lev={frozenset([v]) for v in range(1,N+1)}
for k in range(2,q+1):
    new=set()
    for s in lev:
        for v in s:
            for w in nb[v]:
                if w in s: continue
                if any(w%x==0 or x%w==0 for x in s): continue
                new.add(s|{w})
    lev=new
    prim=sorted(tuple(sorted(s)) for s in lev if reduce(gcd,s)==1)
    def R(t):
        num=sum(F(2*gcd(a,b),a*b) for i,a in enumerate(t) for b in t[i+1:])
        return num/sum(F(1,a) for a in t)
    print(k,len(prim),max(R(t) for t in prim), max(max(t) for t in prim))
    if k==q: open(f'mine_q{q}.txt','w').write('\n'.join(','.join(map(str,t)) for t in prim)+'\n')
