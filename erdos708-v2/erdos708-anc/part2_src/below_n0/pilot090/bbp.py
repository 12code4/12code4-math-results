import sys, time, math
from math import gcd, isqrt
from tri import data
import gscore
sys.setrecursionlimit(10000)
def run(n,M,mode):
    sm,T,E=data(n,M); s=len(sm); idx={v:i for i,v in enumerate(sm)}
    up=[[idx[k*v] for k in range(1,2*n) if k*v<2*n and k*v in idx] for v in sm]
    part={}  # edges by index
    for (y,z) in E:
        if y in idx and z in idx:
            part.setdefault(idx[y],set()).add(idx[z]); part.setdefault(idx[z],set()).add(idx[y])
    L=[M//v for v in sm]; cd=lambda a,b:-(-a//b)
    rM=isqrt(M)
    deg=[len(part.get(i,())) for i in range(s)]
    # suffix of degrees of low values
    low=[sm[i]<=rM for i in range(s)]
    suf=[0]*(s+1)
    for i in range(s-1,-1,-1): suf[i]=suf[i+1]+(deg[i] if low[i] else 0)
    st=dict(nodes=0,minsl={},worst={})
    def dfs(W,inV,LB,e2,start):
        st['nodes']+=1
        m=len(W)
        sl=LB-n-min(n,e2)
        if m>=1:
            if m not in st['minsl'] or sl<st['minsl'][m]: st['minsl'][m]=sl; st['worst'][m]=([sm[i] for i in W],LB,e2)
        cap=2*n
        if mode==1:
            # future E2 bound: edges with an endpoint in future (>start-1) region touching V or future
            Vl=[i for i in inV if low[i]]
            F=sum(sum(1 for z in part.get(y,()) if z>=start and z not in inV) for y in Vl)+suf[start]
            cap=min(cap,n+min(n,e2+F))
        if LB>=cap: return
        for j in range(start,s):
            x=sm[j]
            if any(x%sm[w]==0 for w in W): continue
            add=L[j]-sum(cd(M,x//gcd(x,sm[w])*sm[w]) for w in W)
            new=[u for u in up[j] if u not in inV]
            nv=inV|set(new)
            de=0
            for u in new:
                for z in part.get(u,()):
                    if z in nv and (z not in new or z>=u): de+=1
            dfs(W+[j],nv,LB+max(0,add),e2+de,j+1)
    t=time.time(); dfs([],frozenset(),0,0,0)
    print(n,M,'mode',mode,'s',s,'nodes',st['nodes'],'minslack',st['minsl'],'%.1fs'%(time.time()-t),flush=True)
    for m in sorted(st['worst']): print('   ',m,st['worst'][m])
for n,M in [(40,1440),(60,3240),(80,5760)]:
    while not gscore.is_gs(M,M,2*n-2,gscore.primes_upto(2*n-2)): M+=1
    for mode in (0,1): run(n,M,mode)
