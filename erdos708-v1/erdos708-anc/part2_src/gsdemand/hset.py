# Hall for small values alone, GS demand vs exact min-window supply.
# demand(V) = exact max over A subset GS(M;2n-2), |A|<=n, of #instances of values in V (ignores max A = M: an upper bound)
# supply(V) = min over windows of |union S(v)| (exact when lcm(V) <= cap, else min over x < cap: then only a necessary test)
import sys, math, random
from fractions import Fraction as F
sys.path.insert(0,'.')
from gsdata import *
rnd=random.Random(5)
LO=F(sys.argv[1]); HI=F(sys.argv[2]); ns=[int(x) for x in sys.argv[3].split(',')]; nM=int(sys.argv[4]); steps=int(sys.argv[5]) if len(sys.argv)>5 else 8
npairs=0; pbad=0; nsets=0; sbad=0; worst={}
for n in ns:
    for M in gs_Ms(n,LO,HI,nM):
        tau,G,elems=build(n,M)
        inst={}
        for a,sm,b,c in elems:
            for x in sm: inst[x]=inst.get(x,0)+1
        vs=sorted(inst); prs=[]
        for i,v in enumerate(vs):
            for w in vs[i+1:]:
                dem=demand([v,w],elems,n)[0]; sup,ex=minunion_np([v,w],M); npairs+=1
                if dem>sup: pbad+=1; print("PAIR FAIL",n,M,v,w,dem,sup)
                prs.append((sup-dem,v,w))
        prs.sort(); mslack=prs[0] if prs else None
        # greedy adversarial growth from the 6 tightest pairs and 4 random pairs
        starts=[p[1:] for p in prs[:6]]+[p[1:] for p in rnd.sample(prs,min(4,len(prs)))]
        wset=None
        for st in starts:
            V=list(st)
            for _ in range(steps):
                best=None
                cand=[x for x in vs if x not in V]
                if len(cand)>25: cand=rnd.sample(cand,25)
                for x in cand:
                    W=V+[x]; dem=demand(W,elems,n)[0]; sup,ex=minunion_np(W,M,cap=20000)
                    if best is None or sup-dem<best[0]: best=(sup-dem,x)
                if best is None: break
                V.append(best[1]); W=sorted(V)
                dem,d2,e1=demand(W,elems,n); sup,ex=minunion_np(W,M); nsets+=1
                if dem>sup: sbad+=1; print("SET FAIL",n,M,W,dem,sup,ex)
                if wset is None or sup-dem<wset[0]: wset=(sup-dem,len(W),dem,sup,ex)
        print(f"n {n} M {M} M/n2 {M/n/n:.3f} small {len(vs)} tightest pair (slack,v,w) {mslack} tightest greedy set (slack,m,dem,sup,exact) {wset}",flush=True)
print("pairs",npairs,"fails",pbad,"| greedy sets",nsets,"fails",sbad)
