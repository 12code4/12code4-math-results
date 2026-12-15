# Definition-level W' packability: G | q_1..q_s p_1..p_m, s+m<=k, q composite, sorted decreasingly floor(L/q_(i))>=u+i.
# Exact by enumerating set partitions of the multiset of prime factors into <=k blocks.
from nt import factor
from functools import lru_cache
def _iscomp(x):
    f=factor(x); return sum(f.values())>=2
def partitions(lst,k):
    # all partitions of list lst (multiset as list) into at most k nonempty blocks (blocks as tuples)
    if not lst: yield []; return
    first,rest=lst[0],lst[1:]
    for part in partitions(rest,k):
        for i in range(len(part)):
            yield part[:i]+[part[i]+(first,)]+part[i+1:]
        if len(part)<k: yield part+[(first,)]
def kappa(G,u,L,kmax=4):
    if G==1: return 0
    f=factor(G); lst=[p for p,e in f.items() for _ in range(e)]
    if len(lst)>12: lst=lst  # fine for small
    best=None
    seen=set()
    for part in partitions(lst,kmax):
        prods=sorted((eval('*'.join(map(str,b))) for b in part),reverse=True)
        key=tuple(prods)
        if key in seen: continue
        seen.add(key)
        qs=[q for q in prods if _iscomp(q)]   # sorted decreasingly
        if all(L//q>=u+i+1 for i,q in enumerate(qs)):
            k=len(prods)
            if best is None or k<best: best=k
    return best if best is not None else 99
def packable(G,u,k,L): return kappa(G,u,L,kmax=k)<=k
