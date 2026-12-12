import sys, math, time, numpy as np
from explore import gplus
import gsfast, gscore
from math import gcd
def data(n,M):
    r=2*n-2; ps=gscore.primes_upto(r); G=gplus(n,M)
    T={}; E={}
    for a in G:
        b,c=gsfast.pieces(n,M,a,ps); h=[x for x in (b,c) if 2*n*x>M]
        for x in set(h): T[x]=T.get(x,0)+1
        if len(h)==2: E[(min(h),max(h))]=1
    sm=sorted(v for v in T if v<2*n)
    return sm,T,E
def run(n,M):
    sm,T,E=data(n,M); s=len(sm); smset=set(sm)
    U={v:[k*v for k in range(1,2*n) if k*v<2*n and k*v in smset] for v in sm}
    def e2(V):
        Vs=sorted(V); c=0
        for i,y in enumerate(Vs):
            for z in Vs[i:]:
                if (y,z) in E: c+=1
        return c
    L={v:M//v for v in sm}; cd=lambda a,b:-(-a//b); lcm=lambda a,b:a//gcd(a,b)*b
    worst=[]; cnt=0; t=time.time()
    for i in range(s):
        a=sm[i]
        for j in range(i+1,s):
            b=sm[j]
            if b%a==0: continue
            u2=L[a]+L[b]-cd(M,lcm(a,b))
            for k in range(j+1,s):
                c=sm[k]
                if c%a==0 or c%b==0: continue
                l3=lcm(lcm(a,b),c)
                u3=u2+L[c]-cd(M,lcm(a,c))-cd(M,lcm(b,c))+M//l3
                if u3 < n+40:
                    cnt+=1
                    V=set(U[a])|set(U[b])|set(U[c]); e=e2(V)
                    worst.append((u3-n-min(n,e),a,b,c,u3,e))
    worst.sort()
    print(n,M,'s',s,'triples u3<n+40:',cnt,'worst slack',worst[:4],'%.1fs'%(time.time()-t),flush=True)
for n,M in [(60,3240),(60,3850),(100,9000),(100,10200),(150,20250)]:
    while not gscore.is_gs(M,M,2*n-2,gscore.primes_upto(2*n-2)): M+=1
    run(n,M)
