# hall19 probe: branch-and-bound over sets V of small values (no big classes), window-free ordered union bound
# LB(V+x) = LB(V) + max(0, floor(M/x) - sum_{w in V} ceil(M/lcm(x,w))); a node is FLAGGED if
# LB(V) < min(dem_G(V), n + E2(V)) (possible violator, not certified); subtree pruned when LB(V) >= cap_max,
# cap_max = n + min(n, j(j+1)/2) for the largest depth j reachable (bounded by jmax).
import sys, time, gsfast, gscore
from math import gcd
def run(n, M, jmax=12):
    r=2*n-2; ps=gscore.primes_upto(r); G=gsfast.gs(n,M); assert G[-1]==M
    d1={}; pairel=set()
    for a in G:
        b,c=gsfast.pieces(n,M,a,ps)
        if b>=2*n: continue
        h=[x for x in (b,c) if 2*n*x>M]
        for x in h: d1[x]=d1.get(x,0)+1
        if len(h)==2: pairel.add((min(h),max(h)))
    sv=sorted(v for v in d1 if M//v<=2*n-1); L={v:M//v for v in sv}
    o=lambda a,b: -(-M//(a//gcd(a,b)*b))
    nodes=0; flagged=[]; t=time.time()
    def dfs(V, start, LB, dem, e2):
        nonlocal nodes
        nodes+=1
        j=len(V)
        if j>=1 and LB < min(dem, n+e2): flagged.append(tuple(V))
        if j>=jmax: return
        capmax = 2*n   # k <= n + D <= 2n always (rigorous prune)
        if LB >= capmax: return
        for i in range(start, len(sv)):
            x=sv[i]
            add=L[x]-sum(o(x,w) for w in V)
            e=e2+sum(1 for w in V if (w,x) in pairel)+(1 if (x,x) in pairel else 0)
            dfs(V+[x], i+1, LB+max(0,add), dem+d1[x], e)
    dfs([],0,0,0,0)
    return dict(n=n,M=M,small=len(sv),nodes=nodes,flagged=len(flagged),ex=flagged[:5],sec=round(time.time()-t,1))
if __name__=='__main__':
    a=list(map(int,sys.argv[1:]))
    for n,M,j in zip(a[::3],a[1::3],a[2::3]): print(run(n,M,j),flush=True)
