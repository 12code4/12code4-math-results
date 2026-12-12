# hall10: real-data check of every step of Props S1, Ch, P2, Gm on GS(M;2n-2) (exact integers / rationals).
# a* = M*sqrt(tau)/(2n-1); "x <= a*" is tested exactly as ((2n-1)x)^2*2n <= M^3.
# [inj]   demand(V) <= |U cap (a*,M]| + D(V)          (D(V) = #GS elements with both hard pieces in V)
# [win]   minwindow |U| >= |U cap [1,M]| - E_m,  E_m = 2^(m-1)-1  (exact min over all windows, lcm small)
# [Dm]    D(V) <= m(m+1)/2;  chains: D(V) <= floor(M/v^2)
# [spare] |U cap [1,a*]| >= floor(a*/v) for each v in V
# [concl] demand(V) <= minwindow |U|  (Hall for small values alone)
# plus: where the hypotheses of S1/Ch/P2/Gm hold, the proposition's own sufficient inequality is checked to hold.
import sys, math, random
from fractions import Fraction as F
sys.path.insert(0,'.')
from gsdata import *
rnd=random.Random(11)
LO=F(sys.argv[1]); HI=F(sys.argv[2]); ns=[int(x) for x in sys.argv[3].split(',')]; nM=int(sys.argv[4]); nr=int(sys.argv[5])
cnt={}; bad={}; inrange={}
def chk(k,ok):
    cnt[k]=cnt.get(k,0)+1
    if not ok: bad[k]=bad.get(k,0)+1
def le_astar(x,n,M): return ((2*n-1)*x)**2*2*n <= M**3
def fl_astar(n,M):   # floor(a*)
    lo,hi=0,M
    while lo<hi:
        mid=(lo+hi+1)//2
        if le_astar(mid,n,M): lo=mid
        else: hi=mid-1
    return lo
for n in ns:
    for M in gs_Ms(n,LO,HI,nM):
        tau,G,elems=build(n,M); A_=fl_astar(n,M)
        for a,sm,b,c in elems: chk('lemmaC a>a*', a>A_)
        inst={}
        for a,sm,b,c in elems:
            for x in sm: inst[x]=inst.get(x,0)+1
        vs=sorted(inst)
        Vs=[[v] for v in vs]
        for i,v in enumerate(vs):
            for w in vs[i+1:]: Vs.append([v,w])
        PS=[V for V in Vs if len(V)==2]; Vs=[V for V in Vs if len(V)==1]+(rnd.sample(PS,min(len(PS),int(sys.argv[6]))) if len(sys.argv)>6 else PS)
        chains=[]
        for v in vs:
            ch=[x for x in vs if x%v==0]
            if len(ch)>=2: Vs.append(ch); chains.append(tuple(ch))
        for m in (3,4,5):
            for _ in range(nr):
                if len(vs)>=m: Vs.append(sorted(rnd.sample(vs,m)))
        chains=set(chains)
        for V in Vs:
            m=len(V); Vs_=set(V)
            dem,d2,e1=demand(V,elems,n)
            Uin=sum(1 for t in range(A_+1,M+1) if any(t%v==0 for v in V))
            Ulow=sum(1 for t in range(1,A_+1) if any(t%v==0 for v in V))
            chk('inj',dem<=Uin+d2)
            chk('Dm',d2<=m*(m+1)//2)
            v0=V[0]
            if all(x%v0==0 for x in V): chk('Dchain',d2<=M//(v0*v0))
            for v in V: chk('spare',Ulow>=A_//v)
            mw,ex=minunion_np(V,M)
            if ex: chk('win',mw>=Ulow+Uin-(2**(m-1)-1))
            chk('concl',dem<=mw)
            # propositions' hypotheses
            if m==1 and M*M>=(2*n-1)**2*2*n: inrange['S1']=inrange.get('S1',0)+1; chk('S1 bound',dem<=M//v0)
            if all(x%v0==0 for x in V) and m>=2 and M**3>=(2*n)**3*(2*n-1)**2:
                inrange['Ch']=inrange.get('Ch',0)+1; chk('Ch bound',dem<=M//v0)
            if m==2 and V[1]%V[0]!=0 and M**3>=(2*n)**3*(2*n-1)**2 and M*M>=32*n*(2*n-1)**2:
                inrange['P2']=inrange.get('P2',0)+1; chk('P2 spare>=D+1',Ulow>=d2+1)
        print(f"n {n} M {M} M/n2 {M/n/n:.3f} floor(a*) {A_} small {len(vs)} sets {len(Vs)}",flush=True)
print("tests",cnt); print("failures",bad); print("hypotheses in range",inrange)
