# Real-data check of the steps of Prop V'' (hall8) on GS(M; 2n-2), LO*n^2 <= M < HI*n^2.
# For each (n, M): hard pieces of every element of GS(M;r); small values = hard pieces in (tau,2n);
# "doubles" = elements whose two pieces are both hard (both then small values).
# Sets V of small values: all of them, random subsets of every size, and adversarial ones built from doubles
# (values of the elements with both pieces hard, greedily maximising d/|V|).
# Per (V, window): exact union U of the multiples of V; d_max(V) = #doubles of GS with both pieces in V.
# Asserted (exact integers / rationals):
#   [bin]   if (5/4)^5 >= 2n/tau, some bin [tau(5/4)^j, tau(5/4)^{j+1}) holds >= ceil(m/5) values of V;
#   [K]     for the K = min(5, ceil(m/5)) values in that bin (K>=4): U >= U_K > (M/2n)(K-K(K-1)/10) - K(K+1)/2;
#   [tri]   U > 21M/(16n) - 6 (Triple Lemma', any three values);
#   [case]  the case bound B(m) of Prop V'' (triple if m<=15, K=4 if 16<=m<=20, K=5 if m>=21) is < U;
#   [concl] U >= n + min(n, d_max(V))   (Prop V'' conclusion with the worst d; NOT expected for small n -- reported).
# usage: pv2.py LO HI nlist nM
import sys, math, random
from fractions import Fraction as F
sys.path.insert(0,'..')
from gscore import gs_list, is_gs, primes_upto, factor, divisors
rnd=random.Random(17)
LO=F(sys.argv[1]); HI=F(sys.argv[2]); ns=[int(x) for x in sys.argv[3].split(',')]; nM=int(sys.argv[4])
def lcm(a,b): return a*b//math.gcd(a,b)
def union(vs,X,M):
    U=set()
    for v in vs: U.update(range((X//v+1)*v,X+M+1,v))
    return U
cnt={'bin':0,'K':0,'tri':0,'case':0,'concl':0}; bad={k:0 for k in cnt}; concl_fail=[]; minslack={}
def note(k,s):
    if k not in minslack or s<minslack[k]: minslack[k]=s
nsets=0
for n in ns:
    r=2*n-2; ps=primes_upto(r)
    Ms=[M for M in range(math.ceil(LO*n*n),math.ceil(HI*n*n)) if is_gs(M,M,r,ps)]
    if not Ms: continue
    for M in sorted(set(Ms[(len(Ms)-1)*i//max(1,nM-1)] for i in range(nM))):
        tau=F(M,2*n); G=gs_list(M,r)
        small=set(); doubles=[]
        for a in G:
            b=min(d for d in divisors(factor(a,ps)) if d>tau); c=a//b
            hs=[x for x in (b,c) if x>tau]
            for x in hs:
                if x<2*n: small.add(x)
            if len(hs)==2:
                assert b<2*n and c<2*n
                doubles.append((b,c))
        small=sorted(small)
        if len(small)<3: continue
        Vs=[small]
        for m in range(3,len(small)+1):
            for _ in range(2): Vs.append(sorted(rnd.sample(small,m)))
        # adversarial: grow V from the values of doubles, each step adding the value that adds most doubles
        dv=sorted(set(x for p in doubles for x in p))
        for start in dv[:6]+rnd.sample(dv,min(6,len(dv))):
            V={start}
            while len(V)<len(dv):
                best=max((x for x in dv if x not in V),key=lambda x:(sum(1 for (b,c) in doubles if (b==x or c==x) and (b in V|{x}) and (c in V|{x})),-x))
                V.add(best)
                if len(V)>=3: Vs.append(sorted(V))
        for V in Vs:
            m=len(V); nsets+=1
            Vset=set(V); dmax=sum(1 for (b,c) in doubles if b in Vset and c in Vset)
            target=n+min(n,dmax)
            # bins
            K=None
            if F(5,4)**5>=F(2*n)/tau:
                bins={}
                for v in V:
                    j=0
                    while not (tau*F(5,4)**j<=v<tau*F(5,4)**(j+1)): j+=1
                    bins.setdefault(j,[]).append(v)
                big=max(bins.values(),key=len); cnt['bin']+=1
                if len(big)<-(-m//5): bad['bin']+=1; print("BIN FAIL",n,M,V)
                K=min(5,len(big)); sub=sorted(big)[:K]
            L=1
            for v in V[:6]: L=lcm(L,v)
            for X in (0,-1,L-1-M//2,rnd.randrange(10**9)):
                U=len(union(V,X,M))
                tb=F(21*M,16*n)-6; cnt['tri']+=1; note('tri',U-tb)
                if not U>tb: bad['tri']+=1; print("TRI FAIL",n,M,V,X,U)
                if K is not None and K>=4:
                    UK=len(union(sub,X,M)); kb=F(M,2*n)*(K-F(K*(K-1),10))-F(K*(K+1),2); cnt['K']+=1; note('K',UK-kb)
                    if not (U>=UK>kb): bad['K']+=1; print("K FAIL",n,M,sub,X,UK,float(kb))
                if K is not None:
                    if m<=15: B=tb
                    elif m<=20: B=F(7*M,5*n)-10
                    else: B=F(3*M,2*n)-15
                    cnt['case']+=1; note('case',U-B)
                    if not U>B: bad['case']+=1; print("CASE FAIL",n,M,m,X,U,float(B))
                cnt['concl']+=1; note('concl',U-target)
                if U<target:
                    bad['concl']+=1
                    if len(concl_fail)<15: concl_fail.append((n,M,round(M/n/n,3),m,dmax,U,target))
    print("n",n,"cum",dict(cnt),"bad",dict(bad),flush=True)
print("sets V:",nsets)
print("tests",cnt,"failures",bad)
print("least slack (U - bound):",{k:float(v) for k,v in minslack.items()})
print("conclusion failures (n, M, M/n^2, m, d_max, U, n+min(n,d_max)) first 15:",concl_fail)
