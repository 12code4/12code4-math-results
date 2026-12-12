# hall9: real-data check of the steps of Prop V''' on GS(M; 2n-2), LO*n^2 <= M < HI*n^2 (built on thm6/pv2.py's data).
# Per (V, window), exact integers/rationals:
#   [lcmA]  in a bin [tau*rho^t, tau*rho^(t+1)), rho=A/(A-1): every pair v<w has lcm(v,w) >= A*w      (A in 5..8)
#   [binA]  the fullest bin holds >= ceil(m/B) values, B = least integer with rho^B >= 2n/tau
#   [IA]    for K = min(A, fullest bin) >= 2 values of that bin: U >= U_K > (M/2n)(K - K(K-1)/(2A)) - K(K+1)/2
#   [two]   U > 2M/(2n-1) - 3  (any two values)
#   [concl] U >= n + min(n, d_max(V))  (reported, not expected at small n)
import sys, math, random
from fractions import Fraction as F
sys.path.insert(0,'..')
from gscore import gs_list, is_gs, primes_upto, factor, divisors
rnd=random.Random(23)
LO=F(sys.argv[1]); HI=F(sys.argv[2]); ns=[int(x) for x in sys.argv[3].split(',')]; nM=int(sys.argv[4])
AS=(5,6,7,8)
def union(vs,X,M):
    U=set()
    for v in vs: U.update(range((X//v+1)*v,X+M+1,v))
    return U
cnt={'lcmA':0,'binA':0,'IA':0,'two':0,'concl':0}; bad={k:0 for k in cnt}; minsl={}; cf=[]
def note(k,s):
    if k not in minsl or s<minsl[k]: minsl[k]=s
nsets=0
for n in ns:
    r=2*n-2; ps=primes_upto(r)
    Ms=[M for M in range(math.ceil(LO*n*n),math.ceil(HI*n*n)) if is_gs(M,M,r,ps)]
    if not Ms: continue
    for M in sorted(set(Ms[(len(Ms)-1)*i//max(1,nM-1)] for i in range(nM))):
        tau=F(M,2*n); G=gs_list(M,r); small=set(); doubles=[]
        for a in G:
            b=min(d for d in divisors(factor(a,ps)) if d>tau); c=a//b
            hs=[x for x in (b,c) if x>tau]
            for x in hs:
                if x<2*n: small.add(x)
            if len(hs)==2: doubles.append((b,c))
        small=sorted(small)
        if len(small)<2: continue
        Vs=[small]
        for m in range(2,len(small)+1):
            for _ in range(2): Vs.append(sorted(rnd.sample(small,m)))
        dv=sorted(set(x for p in doubles for x in p))
        for start in dv[:5]+rnd.sample(dv,min(5,len(dv))):
            V={start}
            while len(V)<len(dv):
                best=max((x for x in dv if x not in V),key=lambda x:(sum(1 for (b,c) in doubles if (b==x or c==x) and (b in V|{x}) and (c in V|{x})),-x))
                V.add(best)
                if len(V)>=2: Vs.append(sorted(V))
        for V in Vs:
            m=len(V); nsets+=1; Vset=set(V)
            dmax=sum(1 for (b,c) in doubles if b in Vset and c in Vset); target=n+min(n,dmax)
            subs=[]
            for A in AS:
                rho=F(A,A-1); B=1
                while tau*rho**B<2*n: B+=1
                bins={}
                for v in V:
                    j=0
                    while not (tau*rho**j<=v<tau*rho**(j+1)): j+=1
                    bins.setdefault(j,[]).append(v)
                for bl in bins.values():
                    bl=sorted(bl)
                    for i in range(len(bl)):
                        for j in range(i+1,len(bl)):
                            cnt['lcmA']+=1
                            if math.lcm(bl[i],bl[j])<A*bl[j]: bad['lcmA']+=1
                big=max(bins.values(),key=len); cnt['binA']+=1
                if len(big)<-(-m//B): bad['binA']+=1
                K=min(A,len(big))
                if K>=2: subs.append((A,sorted(big)[:K]))
            X0=1
            for v in V[:6]: X0=math.lcm(X0,v)
            for X in (0,-1,X0-1-M//2,rnd.randrange(10**9)):
                U=len(union(V,X,M))
                tb=F(2*M,2*n-1)-3; cnt['two']+=1; note('two',U-tb)
                if not U>tb: bad['two']+=1
                for A,sub in subs:
                    K=len(sub); UK=len(union(sub,X,M)); kb=F(M,2*n)*(K-F(K*(K-1),2*A))-F(K*(K+1),2)
                    cnt['IA']+=1; note('IA',UK-kb)
                    if not (U>=UK>kb): bad['IA']+=1
                cnt['concl']+=1; note('concl',U-target)
                if U<target:
                    bad['concl']+=1
                    if len(cf)<15: cf.append((n,M,round(M/n/n,3),m,dmax,U,target))
    print("n",n,"cum",dict(cnt),"bad",dict(bad),flush=True)
print("sets V:",nsets)
print("tests",cnt,"failures",bad)
print("least slack (U - bound):",{k:float(v) for k,v in minsl.items()})
print("conclusion failures (n, M, M/n^2, m, d_max, U, n+min(n,d_max)) first 15:",cf)
