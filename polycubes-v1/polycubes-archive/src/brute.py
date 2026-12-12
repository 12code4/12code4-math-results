# Validity check: for every polycube up to size N in Z^d, run the canonical BFS (Redelmeier-style deciding)
# and check that each cell's accepted children lie in its grammar slot set, with |S| = 2d-1-turn-m.
import sys, itertools
d=int(sys.argv[1]); N=int(sys.argv[2])
dirs=[]
for i in range(d):
    for s in (1,-1):
        v=[0]*d; v[i]=s; dirs.append(tuple(v))
def add(a,b): return tuple(x+y for x,y in zip(a,b))
def neg(a): return tuple(-x for x in a)
# enumerate fixed animals by Redelmeier
def redelmeier(N):
    counts=[0]*(N+1); out=[]
    origin=tuple([0]*d)
    def allowed(c):  # cells lexicographically >= origin in the standard sense
        return c>origin
    def rec(animal, untried, seen, n):
        while untried:
            c=untried.pop()
            animal.append(c); counts[n+1]+=1
            out.append(frozenset(animal))
            if n+1<N:
                new=[]
                for dv in dirs:
                    nb=add(c,dv)
                    if allowed(nb) and nb not in seen:
                        new.append(nb)
                for nb in new: seen.add(nb)
                rec(animal, list(untried)+new, seen, n+1)
                for nb in new: seen.discard(nb)
            animal.pop()
    rec([], [origin], {origin}, 0)
    return counts,out
counts,animals=redelmeier(N)
print("animal counts",counts[1:])
order={dv:i for i,dv in enumerate(dirs)}
bad=0
for A in animals:
    root=min(A)
    decided={root}; parent={root:None}; queue=[root]; qi=0
    while qi<len(queue):
        v=queue[qi]; qi+=1
        p=parent[v]
        # grammar slots
        S=set(dirs)
        if p is not None:
            dv=tuple(a-b for a,b in zip(v,p)); S.discard(neg(dv))
            g=parent[p]
            if g is not None:
                dp=tuple(a-b for a,b in zip(p,g))
                if dp!=dv: S.discard(neg(dp))
            # earlier siblings: children of p queued before v
            for s in queue[:qi-1]:
                if parent.get(s)==p and s!=v:
                    ds=tuple(a-b for a,b in zip(s,p))
                    if ds!=neg(dv): S.discard(ds)
        free=[dv2 for dv2 in dirs if add(v,dv2) not in decided]
        ch=[dv2 for dv2 in free if add(v,dv2) in A]
        for dv2 in dirs: decided.add(add(v,dv2))
        for dv2 in ch:
            if dv2 not in S: bad+=1
            c=add(v,dv2); parent[c]=p if False else v; queue.append(c)
        assert set(free)<=S, (A,v,free,S)
    assert set(queue)==A
print("animals checked",len(animals),"violations",bad)
