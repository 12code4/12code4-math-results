# Real-data checks. Own code; imports gs.py / trip.py from hall2 (read first).
# (a) brute force over all d<=M: every a in GS(M;2n-2) with beta_a>M/n has q<=s<=c<n (B2), classes form an antichain,
#     gcd<=min(s,s'), mu<=floor(M/beta)-s+1.
# (b) exact Hall test (bipartite matching beta_a -> distinct multiples) for sampled n-subsets and aligned/random windows.
import sys, random
sys.path.insert(0,'../shared')
from math import gcd
from gs import spf_sieve,in_GS,beta
from trip import triples
spf=spf_sieve(3*10**6)
def structural(n,M,brute):
    r=2*n-2
    if brute:
        T={}
        for d in range(2,M+1):
            if in_GS(d,M,r,spf):
                b=beta(d,M,n,spf)
                if b*n>M: T[d]=b
    else: T=triples(M,n,spf)
    cls={}
    for a,b in T.items():
        q=spf[b]; s=b//q; c=a//b
        assert q<=s<=c<n, ("B2 fails",n,M,a,b)
        cls.setdefault(b,[]).append(a)
    bs=sorted(cls)
    for b in bs:
        s=b//spf[b]
        assert len(cls[b])<=M//b-s+1, ("R3 fails",n,M,b)
        for b2 in bs:
            if b2<b:
                assert b%b2, ("divisibility",n,M,b,b2)
                assert gcd(b,b2)<=min(s,b2//spf[b2])
    return T,cls
def matching(dem,M,X):
    # dem: list of beta (with repetition). Kuhn's algorithm.
    adj=[list(range((X//b+1)*b,X+M+1,b)) for b in dem]
    mt={}
    def aug(i,seen):
        for t in adj[i]:
            if t in seen: continue
            seen.add(t)
            if t not in mt or aug(mt[t],seen):
                mt[t]=i; return True
        return False
    order=sorted(range(len(dem)),key=lambda i:len(adj[i]))
    return sum(aug(i,set()) for i in order)
if __name__=="__main__":
    rnd=random.Random(7)
    sys.setrecursionlimit(10000)
    for n,Ms,brute in [(16,[1024,1100,1300,1600,2047],True),(20,[1600,1750,2000,2500,3577],True),(30,[3600,4000,5000,7000,9858],True),
                       (45,[8100,9000,12000,20000,27168],False),(60,[14400,16000,21600,40000,55770],False),(100,[40000,44000,60000,120000,199999],False),(150,[90000,100000,150000,300000],False)]:
        for M in Ms:
            T,cls=structural(n,M,brute)
            els=list(T)
            if len(els)==0: print("n",n,"M",M,"empty"); continue
            bad=0; tests=0
            for _ in range(40 if n<=60 else 12):
                mode=rnd.randint(0,2)
                if mode==0: A=rnd.sample(els,min(n,len(els)))
                elif mode==1:  # largest betas (fewest multiples)
                    A=sorted(els,key=lambda a:-T[a])[:n]; rnd.shuffle(A); A=A[:rnd.randint(1,min(n,len(A)))]
                else:  # elements around a common prime
                    b0=rnd.choice(list(cls)); p=rnd.choice([spf[b0],b0//spf[b0]])
                    A=[a for a in els if T[a]%p==0]; rnd.shuffle(A); A=A[:n]
                dem=[T[a] for a in A]
                P=1
                for b in set(dem): P=P*b//gcd(P,b)
                for X in [P-1-M//2,P-1,P-M,P-1-rnd.randint(0,M-1),P-1-rnd.randint(0,M-1),rnd.randrange(P)]:
                    tests+=1
                    if matching(dem,M,X)<len(dem): bad+=1; print("HALL VIOLATOR",n,M,sorted(A),X)
            print("n",n,"M",M,"brute" if brute else "triples","|G|",len(T),"classes",len(cls),"structural ok; Hall tests",tests,"violations",bad,flush=True)
