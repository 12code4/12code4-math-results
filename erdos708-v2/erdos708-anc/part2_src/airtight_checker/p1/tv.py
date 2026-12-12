import pickle, itertools, sys
from appA import factor, packable
res=pickle.load(open('gsA.pkl','rb'))
def mtab(M):
    # for each prime p<=M: sorted desc list of v_p(t), t<=M, prefix sums
    T={}
    for p in range(2,M+1):
        if all(p%q for q in range(2,int(p**0.5)+1)):
            vs=[]
            for t in range(1,M+1):
                v=0
                while t%p==0: t//=p; v+=1
                if v: vs.append(v)
            vs.sort(reverse=True)
            T[p]=vs
    return T
def mp(vs,e):
    s=0
    for k,v in enumerate(vs):
        if s>=e: return k
        s+=v
    return len(vs) if s>=e else None
NMAX=int(sys.argv[1])
for n in range(3,NMAX+1):
    r=2*n-2; best=0
    for M,_ in res[n][1]:
        GS=[d for d in range(2,M) if not packable(d,M,r)]
        T=mtab(M); fM=factor(M); F={d:factor(d) for d in GS}
        for S in itertools.combinations(GS,n-1):
            e=dict(fM)
            for d in S:
                for p,k in F[d].items(): e[p]=e.get(p,0)+k
            tv=sum(mp(T[p],k) for p,k in e.items())
            if tv>best: best=tv
    print(n,'max TV',best)
