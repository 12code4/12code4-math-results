# experimental: anneal edge order directly on total split work under a memory budget
import sys, math, random
sys.path.insert(0,'.')
from plan import graph, greedy, anneal, choose_split, profile, radix
def fast_split_work(n, order, dim, budget, combos):
    first={}; fin={}; r=[0]*n
    for t,(u,v) in enumerate(order):
        for w in (u,v):
            if r[w]==0: first[w]=t
            r[w]+=1
            if r[w]==2*dim: fin[w]=t
    late=sorted(range(n),key=lambda s:-first[s]); early=sorted(range(n),key=lambda s:fin[s])
    best=None
    for ka,kb in combos:
        A=late[:ka]; B=[s for s in early if s not in A][:kb]
        sizes,pairs=profile(n,order,dim,A,B)
        if max(pairs)>budget: continue
        w=2**(ka+kb)*sum(sizes)
        if best is None or w<best: best=w
    return best if best is not None else float('inf')
def run(L, iters, seed, budget_gb=9.0):
    dim=3; n,E=graph(L,dim); rng=random.Random(seed)
    budget=int(budget_gb*2**30/8)
    o=anneal(n,greedy(n,E,dim,rng),dim,20000,rng)
    combos=[(a,b) for a in range(0,9) for b in range(0,9) if 6<=a+b<=13]
    cur=o; cc=fast_split_work(n,cur,dim,budget,combos); best=(cc,cur); print("start", "%.3e"%cc, flush=True)
    for it in range(iters):
        T=0.3*(1-it/iters)+1e-3
        new=list(cur); i,j=rng.randrange(len(cur)),rng.randrange(len(cur))
        if rng.random()<0.5: new[i],new[j]=new[j],new[i]
        else: e=new.pop(i); new.insert(j,e)
        nc=fast_split_work(n,new,dim,budget,combos)
        if nc<=cc or (nc<float('inf') and rng.random()<math.exp(-(math.log2(nc)-math.log2(cc))/T)):
            cur,cc=new,nc
            if cc<best[0]: best=(cc,cur); 
        if it%500==0: print(it, "%.3e"%best[0], flush=True)
    return best
if __name__=="__main__":
    L=tuple(map(int,sys.argv[1:7])); b=run(L,int(sys.argv[7]),int(sys.argv[8]))
    print("best work %.3e"%b[0])
