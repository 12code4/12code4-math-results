import sys; import os; sys.path.insert(0,os.path.dirname(os.path.abspath(__file__)))
import kappa as K, random, itertools
from exact_h import h, rshared
from nt import factor
def kgen(G,u,L,kmax,off):
    f=factor(G); lst=[p for p,e in f.items() for _ in range(e)]
    if not lst: return 0
    best=99
    for part in K.partitions(lst,kmax):
        prods=sorted((eval('*'.join(map(str,b))) for b in part),reverse=True)
        qs=[q for q in prods if K._iscomp(q)]
        if off=='noi': ok=all(L//q>=u+1 for q in qs)
        elif off=='m1': ok=all(L//q>=u+i for i,q in enumerate(qs))
        else: ok=all(L//q>=u+i+1 for i,q in enumerate(qs))
        if ok: best=min(best,len(prods))
    return best
if __name__=="__main__":
    # random power test (weak: found 0 violations of the broken rules in ~43,000 tests; see mutate2.py for the exhaustive catch)
    random.seed(int(sys.argv[1])); pool=[x for x in range(4,49) if sum(factor(x).values())>=2]
    res={'ok':[0,0],'noi':[0,0],'m1':[0,0]}
    for t in range(int(sys.argv[2])):
        n=random.randint(3,6); S=sorted(random.sample(pool,n)); M=max(S); x=random.choice([0,random.randint(0,10**5)])
        I=range(x+1,x+M+1); hS=h(S,I)
        for T in itertools.combinations(S,2):
            R=[b for b in S if b not in T]; hr=h(R,I)
            for v in res:
                kk=kgen(T[0]*T[1],hr,M,3,v)
                if kk<=3: res[v][0]+=1; res[v][1]+= hS>hr+kk
    print(res)
