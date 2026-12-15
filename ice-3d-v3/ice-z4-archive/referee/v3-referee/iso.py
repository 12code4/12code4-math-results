# Build G(Lambda) for Lambda=<(19,0,0),(3,1,0),(7,0,1)> directly from the lattice, and find an
# isomorphism from the archived edge list (file numbering) to it.
import sys, itertools
fn=sys.argv[1]; L=[int(x) for x in sys.argv[2:8]]
a,b,c,d,e,f=L   # HNF rows (a,0,0),(b,c,0),(d,e,f)
lines=open(fn).read().split('\n')
n,m=map(int,lines[2].split())
FE=[tuple(map(int,lines[3+i].split())) for i in range(m)]
assert c==1 and f==1 and e==0
# Z^3/Lambda ~ Z_a via phi(x)=x1 - b x2 - d x3 (check generators map to 0)
phi=lambda x:(x[0]-b*x[1]-d*x[2])%a
for g in [(a,0,0),(b,1,0),(d,0,1)]: assert phi(g)==0
n2=a; assert n==n2
ME=set()
for x in range(n):
    for ei in [(1,0,0),(0,1,0),(0,0,1)]:
        y=(x+phi(ei))%n; assert y!=x
        ME.add(frozenset((x,y)))
assert len(ME)==3*n, "not simple"
# admissibility & shortest vector: enumerate small vectors
from itertools import product
short={}
for v in product(range(-6,7),repeat=3):
    l1=sum(map(abs,v))
    if 0<l1<=6 and phi(v)==0: short[l1]=short.get(l1,0)+1
print("lattice vectors by l1 norm (<=6):",dict(sorted(short.items())))
FEs=set(frozenset(x) for x in FE); assert len(FEs)==3*n
adjF={i:set() for i in range(n)}; adjM={i:set() for i in range(n)}
for x,y in FE: adjF[x].add(y); adjF[y].add(x)
for s in ME:
    x,y=tuple(s); adjM[x].add(y); adjM[y].add(x)
assert all(len(adjF[i])==6 for i in range(n))
# backtracking isomorphism sigma: file site -> my site
def bt(sig,used):
    if len(sig)==n: return dict(sig)
    v=len(sig)
    for w in range(n):
        if w in used: continue
        if all(((u in adjF[v])==(sig[u] in adjM[w])) for u in sig):
            sig[v]=w; used.add(w)
            r=bt(sig,used)
            if r: return r
            del sig[v]; used.discard(w)
    return None
sig=bt({},set())
print("sigma", [sig[i] for i in range(n)])
open(fn.split('/')[-1]+'.sigma','w').write(' '.join(str(sig[i]) for i in range(n)))
