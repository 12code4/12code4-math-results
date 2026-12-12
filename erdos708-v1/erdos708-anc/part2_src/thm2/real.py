# Real GS data, 3n^2 <= M < 4n^2: structure lemmas + two-stage SDR (beta's by matching, then big c's off the used spots).
import sys, random, math
sys.path.insert(0,'..')
from gscore import gs_list, is_gs, primes_upto, factor, divisors
from fractions import Fraction as F
def kuhn(adj, forbidden=frozenset()):
    match={}
    def aug(u,seen):
        for t in adj[u]:
            if t in forbidden or t in seen: continue
            seen.add(t)
            if t not in match or aug(match[t],seen): match[t]=u; return True
        return False
    sys.setrecursionlimit(10000)
    for u in range(len(adj)):
        if not aug(u,set()): return None
    return match
def mult(p,X,M): return list(range((X//p+1)*p,X+M+1,p))
rnd=random.Random(3)
tot_struct=0; tests=0; fails=0; fullfail=0
for n in [8,12,16,20,26,32,40]:
    r=2*n-2; ps=primes_upto(r)
    Ms=[M for M in range(3*n*n,4*n*n) if is_gs(M,M,r,ps)]
    pick=sorted(set([Ms[0],Ms[len(Ms)//4],Ms[len(Ms)//2],Ms[3*len(Ms)//4],Ms[-1]]))
    for M in pick:
        G=gs_list(M,r); tau=F(M,2*n); info={}
        for a in G:
            f=factor(a,ps); ds=sorted(divisors(f)); lam=F((2*n-1)*a,M)
            assert sum(f.values())>=3 and max(f)<=r and (2*n-1)*a>2*M
            assert not any(lam<=d<=tau for d in ds), ("GS divisor",a)
            assert all((a//p)*(2*n-1)>M for p in f), ("P",a)
            b=min(d for d in ds if d>tau); c=a//b
            assert c<2*n
            fb=factor(b,ps); q=min(fb); s=b//q
            if sum(fb.values())>=2: assert q<=s<=c and s<=tau, ("s<=c",a)
            else: assert c>tau
            if c>tau: assert tau<b<=c<2*n
            if b>=2*n: assert sum(fb.values())>=2 and c<=tau
            info[a]=(b,c,s); tot_struct+=1
        # class demand bounds on the whole GS
        cls={}; ccls={}
        for a,(b,c,s) in info.items():
            cls.setdefault(b,[]).append(a)
            if c>tau: ccls.setdefault(c,[]).append(a)
        for b,l in cls.items():
            s=info[l[0]][2]
            if b>2*tau: assert len(l)<=M//b-s+1
        for v,l in ccls.items(): assert len(l)<=v-math.floor(tau)
        bs=sorted(cls)
        for i in range(len(bs)):
            for j in range(i):
                assert bs[i]%bs[j], "antichain"
        # n-sets
        others=[a for a in G if a!=M]
        byb=sorted(others,key=lambda a:-info[a][0]); bigc=[a for a in others if info[a][1]>tau]
        fams=[]
        for _ in range(12): fams.append(rnd.sample(others,min(n-1,len(others))))
        fams.append(byb[:n-1]); fams.append(sorted(others,key=lambda a:info[a][0])[:n-1])
        for _ in range(6):
            if len(bigc)>=1: fams.append(rnd.sample(bigc,min(n-1,len(bigc))))
        for v in sorted(ccls,key=lambda v:-len(ccls[v]))[:4]:
            l=[a for a in ccls[v] if a!=M][:n-1]; rest=[a for a in bigc if a not in l]
            fams.append(l+rnd.sample(rest,min(len(rest),n-1-len(l))))
        for p in ps[:4]:
            l=[a for a in others if info[a][0]%p==0 and info[a][0]>2*tau]
            if l: fams.append(rnd.sample(l,min(n-1,len(l))))
        for fam in fams:
            A=[M]+fam
            betas=[info[a][0] for a in A]; cs=[info[a][1] for a in A if info[a][1]>tau]
            P=1
            for x in set(betas+cs):
                if P<10**60: P=P*x//math.gcd(P,x)
            for X in [P-1-M//2,P-1,P-M,P-1-rnd.randrange(M),rnd.randrange(10**12),0]:
                tests+=1
                adj=[mult(b,X,M) for b in betas]
                m1=kuhn(adj)
                if m1 is None: fails+=1; print("BETA STAGE FAIL",n,M,A,X); continue
                used=frozenset(m1.keys())
                m2=kuhn([mult(c,X,M) for c in cs],used)
                if m2 is None: fails+=1; print("C STAGE FAIL",n,M,A,X)
        print("n",n,"M",M,"M/n^2 %.3f"%(M/n/n),"|GS|",len(G),"type(ii)",len(bigc),"c-classes",len(ccls),"fams",len(fams),"cum tests",tests,"fails",fails,flush=True)
print("structure checks on",tot_struct,"elements OK; two-stage tests",tests,"fails",fails)
