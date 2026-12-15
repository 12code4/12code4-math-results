# gen.py: quotient graph Z^k / Lambda (Lambda given by k basis rows, lower-triangular HNF
# rows r_i with r_i[i]>0 and r_i[j]=0 for j>i), edges x ~ x+e_i; writes "n D m" + edges
# ordered by a site order (default lexicographic, last coordinate slowest).
import sys, itertools
def make(Bas, order=None):
    k=len(Bas)
    diag=[Bas[i][i] for i in range(k)]
    def red(p):
        p=list(p)
        for i in reversed(range(k)):
            q=p[i]//Bas[i][i]
            if q:
                for j in range(k): p[j]-=q*Bas[i][j]
        return tuple(p)
    S=[tuple(reversed(t)) for t in itertools.product(*[range(diag[i]) for i in reversed(range(k))])]
    idx={s:i for i,s in enumerate(S)}
    E=[]
    for s in S:
        for i in range(k):
            t=list(s); t[i]+=1
            E.append((idx[s],idx[red(t)]))
    n=len(S)
    if order is None: order=list(range(n))
    done=[False]*len(E); out=[]
    inc=[[] for _ in range(n)]
    for j,(u,v) in enumerate(E):
        if u==v: raise SystemExit("loop edge: lattice has a unit vector")
        inc[u].append(j); inc[v].append(j)
    for s in order:
        for j in inc[s]:
            if not done[j]: done[j]=True; out.append(E[j])
    return n, 2*k, out
if __name__=="__main__":
    Bas=eval(sys.argv[1]); n,D,E=make(Bas)
    print(n,D,len(E))
    for u,v in E: print(u,v)
