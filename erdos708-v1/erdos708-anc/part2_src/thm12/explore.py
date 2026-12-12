# diagnostic: inf of v_max*E(V) over K-antichains (exact), with/without ratio bound; and the Harris bound H.
import sys, itertools, math
from fractions import Fraction as F
def lcm(a,b): return a*b//math.gcd(a,b)
def lcml(xs):
    l=1
    for x in xs: l=lcm(l,x)
    return l
def favoid(ms):
    tot=F(0)
    for r in range(len(ms)+1):
        for S in itertools.combinations(ms,r): tot+=F((-1)**r,lcml(S))
    return tot
def Fexact(V):  # v_max*E(V), chain rule largest first
    V=sorted(V); K=len(V); vm=V[-1]; tot=F(0)
    for i in range(K):
        bs=[V[j]//math.gcd(V[i],V[j]) for j in range(i+1,K)]
        tot+=F(vm,V[i])*favoid(bs)
    return tot
def H(V):
    V=sorted(V); K=len(V); vm=V[-1]; tot=F(0)
    for i in range(K):
        p=F(vm,V[i])
        for j in range(i+1,K): p*=1-F(math.gcd(V[i],V[j]),V[j])
        tot+=p
    return tot
K=int(sys.argv[1]); N=int(sys.argv[2]); rho=F(sys.argv[3]) if len(sys.argv)>3 else None
res=[]
for top in range(2,N+1):
    cands=[x for x in range(2,top) if top%x and (rho is None or rho*x>top)]
    for S in itertools.combinations(cands,K-1):
        V=list(S)+[top]
        if any(b%a==0 for a,b in itertools.combinations(V,2)): continue
        if math.gcd(*V)!=1: continue
        res.append((Fexact(V),V))
res.sort()
for e,V in res[:8]: print(float(e),e,V,'H=',float(H(V)))
hs=sorted((H(V),V) for e,V in res)
print('min H', float(hs[0][0]), hs[0][1], [ (float(h),V) for h,V in hs[:5]])
