import math, random, sys
sys.path.insert(0,'.')
from plan import graph, radix, logcost, greedy, anneal
def edges_from_perm(n, E, perm):
    pos={v:i for i,v in enumerate(perm)}
    adj=[[] for _ in range(n)]
    for (u,v) in E: adj[u].append((u,v)); adj[v].append((u,v))
    order=[]; r=[0]*n
    for v in perm:
        es=[e for e in adj[v] if pos[e[0]]<=pos[v] and pos[e[1]]<=pos[v] and not (pos[e[0]]==pos[v] and pos[e[1]]==pos[v])]
        # edges to earlier vertices: other endpoint earlier
        es=[e for e in adj[v] if pos[e[0] if e[1]==v else e[1]]<pos[v]]
        es.sort(key=lambda e: -r[e[0] if e[1]==v else e[1]])
        for e in es: order.append(e); r[e[0]]+=1; r[e[1]]+=1
    return order
def wcost(n,order,dim):
    pk,w=logcost(n,order,dim); return math.log2(w)+n, pk
def anneal_perm(n,E,dim,iters,rng):
    perm=list(range(n)); rng.shuffle(perm)
    cur=perm; cc=wcost(n,edges_from_perm(n,E,cur),dim); best=(cc,cur)
    for it in range(iters):
        T=1.0*(1-it/iters)+1e-3
        new=list(cur); i,j=rng.randrange(n),rng.randrange(n)
        if rng.random()<0.5: new[i],new[j]=new[j],new[i]
        else: x=new.pop(i); new.insert(j,x)
        nc=wcost(n,edges_from_perm(n,E,new),dim)
        if nc<=cc or rng.random()<math.exp(-(nc[0]-cc[0])/T):
            cur,cc=new,nc
            if cc<best[0]: best=(cc,cur)
    return best
if __name__=="__main__":
    L=tuple(map(int,sys.argv[1:7])); n,E=graph(L,3); rng=random.Random(1)
    o=anneal(n,greedy(n,E,3,rng),3,20000,rng); print("edge-anneal: log2work, peak", wcost(n,o,3))
    for s in range(3):
        b=anneal_perm(n,E,3,6000,random.Random(s)); print("perm-anneal", b[0])
