# Sublattices of Z^3 (HNF), quotient sites, neighbours; frontier size estimate for sweep.
import itertools, math, sys
def hnf_list(n):
    out=[]
    for a in range(1,n+1):
        if n%a: continue
        for c in range(1,n//a+1):
            if (n//a)%c: continue
            f=n//(a*c)
            for b in range(a):
                for d in range(a):
                    for e in range(c):
                        out.append(((a,0,0),(b,c,0),(d,e,f)))
    return out
def reduce(B,p):
    (a,_,_),(b,c,_),(d,e,f)=B
    x,y,z=p
    k=z//f; x-=k*d; y-=k*e; z-=k*f
    k=y//c; x-=k*b; y-=k*c
    x%=a
    return (x,y,z)
def minl1(B, R=4):
    # min l1 norm of nonzero lattice vector (search small coeffs)
    best=99
    for co in itertools.product(range(-R,R+1),repeat=3):
        if co==(0,0,0): continue
        v=[sum(co[i]*B[i][j] for i in range(3)) for j in range(3)]
        best=min(best,sum(map(abs,v)))
    return best
def sites(B):
    (a,_,_),(b,c,_),(d,e,f)=B
    return [(x,y,z) for z in range(f) for y in range(c) for x in range(a)]
def graph(B):
    S=sites(B); idx={s:i for i,s in enumerate(S)}
    E=[]
    for s in S:
        for dvec in ((1,0,0),(0,1,0),(0,0,1)):
            t=reduce(B,(s[0]+dvec[0],s[1]+dvec[1],s[2]+dvec[2]))
            E.append((idx[s],idx[t]))
    return len(S),E
def sweep_cost(n,E,order,D=6):
    pos={s:i for i,s in enumerate(order)}
    inc=[[] for _ in range(n)]
    for k,(u,v) in enumerate(E): inc[u].append(k); inc[v].append(k)
    dec=[0]*n; opened=[False]*n; decided=[False]*len(E)
    def radix(s):
        k=dec[s]; r=D-k; lo=max(0,D//2-r); hi=min(k+1,D//2+1); return hi-lo+1
    logsize=n*math.log2(2); mx=logsize; tot=0.0
    for s in order:
        for k in inc[s]:
            if decided[k]: continue
            u,v=E[k]
            old=math.log2(radix(u))+ (math.log2(radix(v)) if v!=u else 0)
            decided[k]=True; dec[u]+=1; dec[v]+=1
            new=math.log2(radix(u))+ (math.log2(radix(v)) if v!=u else 0)
            logsize+=new-old; mx=max(mx,logsize); tot+=2**logsize
        logsize-= math.log2(radix(s)); logsize+=1  # close -> b radix 2
        tot+=2**logsize
    return mx, tot
if __name__=="__main__":
    for n in range(int(sys.argv[1]),int(sys.argv[2])+1):
        res=[]
        seen=set()
        for B in hnf_list(n):
            if minl1(B)<3: continue
            nn,E=graph(B)
            mx,tot=sweep_cost(nn,E,list(range(nn)))
            res.append((mx,tot,B))
        res.sort()
        print(n,len(res), [(round(r[0],1),r[2]) for r in res[:3]])
