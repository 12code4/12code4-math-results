import random, itertools, nc
from certify import run_closure, check_flow
random.seed(1)
for n in (4,5):
    parts, index, src, dst = nc.build(n); src=list(src); dst=list(dst)
    N=len(parts)
    succ=[[] for _ in range(N)]
    for a,b in zip(src,dst): succ[a].append(b)
    # enumerate up-sets by brute force for n=4 (14 elems); n=5 via random subsets closure
    def closed(Uset): return all(b in Uset for a in Uset for b in succ[a])
    ups=[]
    if n==4:
        for m in range(1<<N):
            Uset={i for i in range(N) if m>>i&1}
            if closed(Uset): ups.append(Uset)
    else:
        # all up-sets generated as up-closures of antichains: brute over subsets of rank-<=2 generators is too many; use closures of random sets
        seen=set()
        for _ in range(20000):
            st=[i for i in range(N) if random.random()<0.08]
            U=set(st)
            while st:
                u=st.pop()
                for v in succ[u]:
                    if v not in U: U.add(v); st.append(v)
            seen.add(frozenset(U))
        ups=[set(u) for u in seen]
    agree=0
    for trial in range(200):
        W=[random.randint(-50,50) for _ in range(N)]
        flow,need,af,sf,tf,cut=run_closure(W,src,dst,"t")
        best=min(sum(W[i] for i in U) for U in ups+[set()])
        lp = sum(W[i] for i in cut) if cut else 0
        # min closure value = sum_{W<0} W + mincut = flow - need
        assert flow-need == lp, (flow-need, lp)
        if n==4: assert lp==best,(lp,best)
        else: assert lp<=best
        if flow==need: assert check_flow(W,src,dst,af,sf,tf) is None and best>=0
        agree+=1
    print(n, "ok", agree, "upsets", len(ups))
