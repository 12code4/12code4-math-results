# exact h(S,I): least |B|, B subset of I, prod S | prod B. DP over capped deficit vectors.
from nt import factor
def need(S):
    e={}
    for a in S:
        for p,v in factor(a).items(): e[p]=e.get(p,0)+v
    return e
def h(S,I):
    e=need(S); ps=sorted(e)
    if not ps: return 0
    start=tuple(e[p] for p in ps)
    items=[]
    for t in I:
        v=[]
        for p in ps:
            c=0; x=t
            while x%p==0 and c<e[p]: x//=p; c+=1
            v.append(c)
        if any(v): items.append(tuple(v))
    dist={start:0}
    for it in items:
        new=dict(dist)
        for st,c in dist.items():
            ns=tuple(max(0,a-b) for a,b in zip(st,it))
            if new.get(ns,1e9)>c+1: new[ns]=c+1
        dist=new
    z=tuple(0 for _ in ps)
    return dist.get(z)
def rshared(S,a):
    others=1
    for b in S:
        if b!=a: others*=b
    r=1
    for p,v in factor(a).items():
        if others%p==0: r*=p**v
    return r
