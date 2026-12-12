# Real GS data, LO*n^2 <= M < HI*n^2: structure lemmas + JOINT Hall test on all hard pieces (>tau) by exact matching,
# plus the case inequalities (alpha),(beta) of Prop. J.  usage: real2.py LO HI [nlist] [nM]
import sys, random, math
sys.path.insert(0,'..')
from gscore import gs_list, is_gs, primes_upto, factor, divisors
from fractions import Fraction as F
sys.setrecursionlimit(100000)
def kuhn(adj):
    match={}
    def aug(u,seen):
        for t in adj[u]:
            if t in seen: continue
            seen.add(t)
            if t not in match or aug(match[t],seen): match[t]=u; return True
        return False
    m=0
    for u in sorted(range(len(adj)),key=lambda u:len(adj[u])):
        if aug(u,set()): m+=1
    return m
def mult(p,X,M): return list(range((X//p+1)*p,X+M+1,p))
LO=F(sys.argv[1]); HI=F(sys.argv[2])
ns=[int(x) for x in sys.argv[3].split(',')] if len(sys.argv)>3 else [8,12,16,20,26,32,40]
nM=int(sys.argv[4]) if len(sys.argv)>4 else 6
strict = LO>=2   # assert structure only in the theorem's range
rnd=random.Random(5)
tot=0; tests=0; fails=0; sfail=0
for n in ns:
    r=2*n-2; ps=primes_upto(r)
    Ms=[M for M in range(math.ceil(LO*n*n),math.ceil(HI*n*n)) if is_gs(M,M,r,ps) and (not strict or M>=(n+1)*(2*n-1))]
    if not Ms: print("n",n,"no admissible M"); continue
    pick=sorted(set(Ms[(len(Ms)-1)*i//(nM-1)] for i in range(nM)))
    for M in pick:
        G=gs_list(M,r); tau=F(M,2*n); info={}; bad=0
        for a in G:
            f=factor(a,ps); ds=sorted(divisors(f)); lam=F((2*n-1)*a,M)
            b=min(d for d in ds if d>tau); c=a//b
            fb=factor(b,ps); q=min(fb); s=b//q; comp=sum(fb.values())>=2
            conds=[sum(f.values())>=3, max(f)<=r, (2*n-1)*a>2*M, not any(lam<=d<=tau for d in ds), c<2*n,
                   (not comp) or (q<=s<=c and s<=tau), (c<=tau) or (tau<b<=c<2*n), (b<2*n) or (comp and c<=tau)]
            if not all(conds):
                bad+=1
                if strict: print("STRUCT FAIL",n,M,a,conds)
            info[a]=(b,c,s); tot+=1
        sfail+=bad
        hard=lambda a:[x for x in info[a][:2] if x>tau]
        cls={}
        for a,(b,c,s) in info.items():
            if b>=2*n: cls.setdefault(b,[]).append(a)
        for b,l in cls.items():
            s=info[l[0]][2]
            if len(l)>M//b-s+1 and strict: print("DEMAND FAIL",n,M,b)
        bs=sorted(set(v[0] for v in info.values()))
        for i in range(len(bs)):
            for j in range(i):
                assert bs[i]%bs[j], "antichain"
        small=sorted(set(x for a in G for x in hard(a) if x<2*n))
        # (alpha): exact min over all windows of |S(v) u S(v')| ; (beta): floor(M/v)
        minu=10**9
        for i in range(len(small)):
            for j in range(i):
                v,w=small[j],small[i]; l=v*w//math.gcd(v,w)
                # min union = floor(M/v)+floor(M/w)-ceil(M/l) is a valid lower bound; exact min is >= it
                minu=min(minu,M//v+M//w-(-(-M//l)))
        if strict:
            assert minu>=2*n or len(small)<2, ("alpha",n,M,minu)
            assert M//(2*n-1)>=n+1
        others=[a for a in G if a!=M]
        two=[a for a in others if len(hard(a))==2]; bigb=[a for a in others if info[a][0]>=2*n]
        smallb=[a for a in others if info[a][0]<2*n]
        fams=[]
        take=lambda l,m: rnd.sample(l,min(m,len(l)))
        for _ in range(8): fams.append(take(others,n-1))
        fams.append(sorted(others,key=lambda a:-info[a][0])[:n-1]); fams.append(sorted(others,key=lambda a:info[a][0])[:n-1])
        fams.append(sorted(bigb,key=lambda a:info[a][0])[:n-1])   # smallest big betas (most multiples needed)
        for _ in range(5):
            l=take(two,n-1); fams.append(l+take([a for a in others if a not in l],n-1-len(l)))
            l=take(smallb,n-1); fams.append(l+take([a for a in others if a not in l],n-1-len(l)))
            l=take(bigb,n-1); fams.append(l+take([a for a in others if a not in l],n-1-len(l)))
        # largest piece-value classes
        cnt={}
        for a in others:
            for x in hard(a): cnt.setdefault(x,[]).append(a)
        for v in sorted(cnt,key=lambda v:-len(cnt[v]))[:5]:
            l=take(cnt[v],n-1); fams.append(l+take([a for a in others if a not in l],n-1-len(l)))
        for p in ps[:5]:
            l=[a for a in others if all(x%p==0 for x in hard(a))]
            if l: l=take(l,n-1); fams.append(l+take([a for a in others if a not in l],n-1-len(l)))
        for fam in fams:
            A=[M]+fam
            pcs=[x for a in A for x in hard(a)]
            allp=[x for a in A for x in info[a][:2] if x>1]
            P=1; Pp=1
            for x in sorted(set(pcs)):
                if P<10**40: P=P*x//math.gcd(P,x)
            for p in ps: Pp*=p**int(math.log(M,p))
            for X in [P-1-M//2,P-1,P-M,P-1-rnd.randrange(M),Pp-1-M//2,Pp-1-rnd.randrange(M),rnd.randrange(10**12),0]:
                tests+=1
                m=kuhn([mult(x,X,M) for x in pcs])
                if m<len(pcs):
                    fails+=1; m2=kuhn([mult(x,X,M) for x in allp])
                    print("HARD-PIECE HALL FAIL n",n,"M",M,"M/n^2 %.3f"%(M/n/n),"A",sorted(A),"X",X,"matched",m,"of",len(pcs),"| all pieces matched",m2,"of",len(allp),flush=True)
        print("n",n,"M",M,"M/n^2 %.3f"%(M/n/n),"|GS|",len(G),"2-hard",len(two),"small-beta",len(smallb),"big-beta",len(bigb),"small values",len(small),"min pair union",minu if len(small)>1 else '-',"struct bad",bad,"cum tests",tests,"fails",fails,flush=True)
print("structure checks on",tot,"elements, violations",sfail,"; joint hard-piece matching tests",tests,"fails",fails)
