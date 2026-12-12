# Abstract test of Prop X'' (C k^2 <= M < 4k^2). pool/antichain helpers imported from hall3/propx.py (read first).
import sys, random, time
sys.path.insert(0,'../thm1')
from propx import spf_sieve, moduli, antichain
from math import gcd, isqrt, ceil
from fractions import Fraction as F
def epsup(M,k):
    x=F(M,k**3); rt=F(isqrt(x.numerator*10**12//x.denominator)+1,10**6)   # >= sqrt(x)
    return max(rt,x)
def hyp(C,T,s,e): return F(1)/T+(1+e)*(1+F(1,s))**2/C<=1 and s*(1-T/C)>=F(1,2)+T/(2*C)
def run(C,T,ks,rnd,spf,nrand=20,nstar=1):
    t0=time.time(); tot=0;c1=0;c2=0;skip=0;bad=0;badconc=0;mins=10**9;maxratio=0
    for k in ks:
        for M in sorted(set(ceil(x*k*k)+d for x,d in [(C,0),(C,k),(C+F(1,4),0),(C+1,0)] if ceil(x*k*k)+d<4*k*k)):
            pool=moduli(M,k,spf)
            if not pool: continue
            e=epsup(M,k)
            byS={};byQ={}
            for b,s in pool: byS.setdefault(s,[]).append((b,s)); byQ.setdefault(b//s,[]).append((b,s))
            fams=[antichain(pool,rnd,rnd.randint(1,max(1,min(len(pool),k)))) for _ in range(nrand)]
            lowb=sorted(pool); lows=sorted(pool,key=lambda t:t[1])
            for sz in (2,3,5,8,k//8,k//4,k//2,k):
                for src in (lowb,lows):
                    R=[]
                    for b,s in src:
                        if all(b%b2 and b2%b for b2,_ in R): R.append((b,s))
                        if len(R)>=sz: break
                    fams.append(R)
            for d in (byS,byQ):
                keys=[key for key,l in d.items() if len(l)>=2]
                for key in (keys if nstar else rnd.sample(keys,min(len(keys),12))):
                    lst=d[key]; fams.append(antichain(lst,rnd,len(lst))); fams.append(antichain(lst,rnd,rnd.randint(2,len(lst))))
            for R in fams:
                if not R: continue
                P=1
                for b,_ in R:
                    if P<10**60: P=P*b//gcd(P,b)
                sig=min(s for _,s in R); h=hyp(C,T,sig,e)
                for X in [P-1-rnd.randint(0,M-1) for _ in range(2)]+[P-1-M//2,P-1,P-M,rnd.randrange(P)]:
                    sets=[set(range((X//b+1)*b,X+M+1,b)) for b,s in R]
                    U=set().union(*sets); L=[len(S) for S in sets]; Lam=sum(L)
                    dem=sum(L[i]-R[i][1]+1 for i in range(len(R)))
                    tot+=1
                    conc=len(U)>=min(k,dem)
                    if not conc: badconc+=1; print("CONCLUSION FALSE (hyp %s)"%h,C,k,M,R,X)
                    if not h: skip+=1; continue
                    mins=min(mins,len(U)-min(k,dem))
                    if Lam>=T*k:
                        c1+=1
                        if len(U)<k: bad+=1; print("case1 fail",k,M,R,X)
                        if len(R)<=60:   # intermediate inequality of Case 1
                            sov=2*sum(len(sets[i]&sets[j]) for i in range(len(R)) for j in range(i))
                            Y=sum(F(M,b) for b,_ in R); bound=F(k,M)*(1+e)*Y*Y
                            if sov>bound: bad+=1; print("case1 pair-sum bound fails",k,M,R,X)
                            if bound>0: maxratio=max(maxratio,float(sov/bound))
                    else:
                        c2+=1
                        sov=sum(len(sets[i]&sets[j]) for i in range(len(R)) for j in range(i))
                        if sov>sum(s-1 for b,s in R): bad+=1; print("case2 fail",k,M,R,X)
    print("C",float(C),"T",float(T),"ks",ks,"tests",tot,"hyp met: case1",c1,"case2",c2,"hyp not met",skip,"failures(hyp met)",bad,
          "conclusion false anywhere",badconc,"min slack",mins,"max pair-sum/bound %.3f"%maxratio,"time %.0fs"%(time.time()-t0),flush=True)
if __name__=="__main__":
    rnd=random.Random(11); spf=spf_sieve(10**5)
    which=sys.argv[1] if len(sys.argv)>1 else "a"
    if which=="a":
        run(F(3),F(2637,1000),[18,20,24,30,40,50,60,80],rnd,spf)
        run(F(5,2),F(93,40),[64,80,100,150,200,300],rnd,spf)
        run(F(9,4),F(4329,2000),[250,300,400],rnd,spf,nrand=10,nstar=0)
    else:
        run(F(21,10),F(41349,20000),[1500],rnd,spf,nrand=3,nstar=0)
