# Test of Proposition X (abstract form) and of each intermediate inequality. Own code.
# Moduli: beta=q*s, q=least prime factor, q<=s, q*s*s<=M, beta>M/k, antichain under divisibility.
# Window (X, X+M]. Checks |U| >= min(k, sum(L_i-s_i+1)) and the bounds used in the proof.
import sys, random
from math import gcd, isqrt
def spf_sieve(N):
    spf=list(range(N+1))
    for i in range(2,isqrt(N)+1):
        if spf[i]==i:
            for j in range(i*i,N+1,i):
                if spf[j]==j: spf[j]=i
    return spf
def moduli(M,k,spf):
    out=[]
    for s in range(2,k):
        for q in range(2,s+1):
            if spf[q]!=q or spf[s]<q: continue
            b=q*s
            if b*k>M and b*s<=M: out.append((b,s))
    return out
def check(M,k,R,X,stats):
    # R list of (beta,s)
    sets=[]; 
    for b,s in R:
        first=(X//b+1)*b
        sets.append(set(range(first,X+M+1,b)))
    U=set().union(*sets); L=[len(S) for S in sets]
    Lam=sum(L); r=len(R); dem=sum(L[i]-R[i][1]+1 for i in range(r))
    target=min(k,dem)
    ok=len(U)>=target
    # intermediate: pairwise overlap bound
    for i in range(r):
        assert R[i][1]<=L[i], "L>=s fails"
        for j in range(i):
            g=gcd(R[i][0],R[j][0]); ov=len(sets[i]&sets[j])
            assert g<=min(R[i][1],R[j][1])
            assert ov<=1+M*g/(R[i][0]*R[j][0])+1e-9, "overlap bound fails"
    if Lam>=3*k:
        stats['c1']+=1
        if len(U)<k: ok=False
    else:
        stats['c2']+=1
        sov=sum(len(sets[i]&sets[j]) for i in range(r) for j in range(i))
        if sov>sum(s-1 for b,s in R): ok=False; print("case-2 Bonferroni inequality fails",M,k,R,X)
    stats['minslack']=min(stats['minslack'],len(U)-target)
    return ok
def antichain(pool,rnd,r):
    R=[]
    for b,s in rnd.sample(pool,min(len(pool),3*r)):
        if all(b%b2 and b2%b for b2,_ in R): R.append((b,s))
        if len(R)==r: break
    return R
if __name__=="__main__":
    rnd=random.Random(1)
    spf=spf_sieve(10**5)
    for k in list(range(6,41))+[50,60,80,100,150]:
        for M in sorted(set([4*k*k,4*k*k+k,5*k*k,6*k*k,int(2*k**2.5),int(k**2.5),8*k*k])):
            if M<4*k*k: continue
            pool=moduli(M,k,spf)
            if not pool: continue
            stats={'c1':0,'c2':0,'minslack':10**9}; bad=0; trials=0
            byS={}
            for b,s in pool: byS.setdefault(s,[]).append((b,s))
            byQ={}
            for b,s in pool: byQ.setdefault(b//s,[]).append((b,s))
            fams=[]
            for _ in range(60 if k<=60 else 15):
                fams.append(antichain(pool,rnd,rnd.randint(1,max(1,min(len(pool),k)))))
            for d in (byS,byQ):
                for key,lst in d.items():
                    if len(lst)>=2:
                        fams.append(antichain(lst,rnd,len(lst)))
                        fams.append(antichain(lst,rnd,rnd.randint(2,len(lst))))
            # stars plus extras
            for R in fams:
                if not R: continue
                P=1
                for b,_ in R: P=P*b//gcd(P,b)
                Xs=[P-1-rnd.randint(0,M-1) for _ in range(4)]+[P-1-M//2,P-1,P-M, rnd.randrange(P)]
                for X in Xs:
                    trials+=1
                    if not check(M,k,R,X,stats): bad+=1; print("VIOLATION",M,k,R,X)
            print("k",k,"M",M,"pool",len(pool),"trials",trials,"case1",stats['c1'],"case2",stats['c2'],"min(|U|-target)",stats['minslack'],"bad",bad,flush=True)
