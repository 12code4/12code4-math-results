# Test Prop X' (M>=C k^2) abstractly. imports pool/antichain helpers from hall3/propx.py (read first).
import sys, random
sys.path.insert(0,'../thm1')
from propx import spf_sieve, moduli, antichain
from math import gcd
from fractions import Fraction as F
PAR={F(7,2):F(13,5), F(13,4):None, F(31,10):None}
def I(C,T,s): return F(1)/T+(1+(1+F(1,s))**2)/C<=1 and s*(1-T/C)>=F(1,2)+T/(2*C)
def run(C,T,ks,rnd,spf):
    tot=0;c1=0;c2=0;skip=0;bad=0;badconc=0;mins=10**9
    for k in ks:
        for M in sorted(set([int(C*k*k)+ (0 if (C*k*k).denominator==1 else 1), int(C*k*k)+k+1, int((C+F(1,4))*k*k)+1])):
            pool=moduli(M,k,spf)
            if not pool: continue
            byS={};byQ={}
            for b,s in pool: byS.setdefault(s,[]).append((b,s)); byQ.setdefault(b//s,[]).append((b,s))
            fams=[antichain(pool,rnd,rnd.randint(1,max(1,min(len(pool),k)))) for _ in range(25)]
            for d in (byS,byQ):
                for lst in d.values():
                    if len(lst)>=2: fams.append(antichain(lst,rnd,len(lst))); fams.append(antichain(lst,rnd,rnd.randint(2,len(lst))))
            for R in fams:
                if not R: continue
                P=1
                for b,_ in R: P=P*b//gcd(P,b)
                sig=min(s for _,s in R)
                for X in [P-1-rnd.randint(0,M-1) for _ in range(3)]+[P-1-M//2,P-1,P-M,rnd.randrange(P)]:
                    sets=[set(range((X//b+1)*b,X+M+1,b)) for b,s in R]
                    U=set().union(*sets); L=[len(S) for S in sets]; Lam=sum(L)
                    dem=sum(L[i]-R[i][1]+1 for i in range(len(R)))
                    tot+=1
                    conc=len(U)>=min(k,dem)
                    if not conc: badconc+=1
                    if not I(C,T,sig): skip+=1; continue   # hypotheses (I1),(I2) not met: conclusion recorded only
                    mins=min(mins,len(U)-min(k,dem))
                    if not conc: bad+=1; print("VIOLATION",C,k,M,R,X)
                    if Lam>=T*k:
                        c1+=1
                        if len(U)<k: bad+=1; print("case1 fail",k,M,R,X)
                    else:
                        c2+=1
                        sov=sum(len(sets[i]&sets[j]) for i in range(len(R)) for j in range(i))
                        if sov>sum(s-1 for b,s in R): bad+=1; print("case2 fail",k,M,R,X)
    print("C",float(C),"T",float(T),"tests",tot,"hyp met: case1",c1,"case2",c2,"hyp not met",skip,"failures(hyp met)",bad,"conclusion false anywhere",badconc,"min slack",mins,flush=True)
if __name__=="__main__":
    rnd=random.Random(7); spf=spf_sieve(10**5)
    run(F(7,2),F(26,10),list(range(20,61,4))+[80,100,150,200],rnd,spf)
    run(F(13,4),F(2769,1000),[40,60,80,100,150,200,300],rnd,spf)
    run(F(31,10),F(59,20),[100,150,200,300,400,600],rnd,spf)
