# Real-data check of the one-small-value case (Prop. XV): v > M/n a small value, big-beta classes with beta > M/k.
# Asserts the step inequalities that need no largeness hypothesis and the conclusion |U*| >= min(k, L_v + sum(L_i-s_i+1)).
import sys, math, random
sys.path.insert(0,'..')
sys.path.insert(0,'../thm3')
from gscore import gs_list, is_gs, primes_upto, factor, divisors
from real2k import mult
rnd=random.Random(4); tests=0; bad=0; bonf_ok=0; bonf_no=0; minsl=None; nv=0
for n in (12,16,20,26,32,40):
    r=2*n-2; ps=primes_upto(r)
    Ms=[M for M in range(math.ceil(1.6*n*n),2*n*n+n) if is_gs(M,M,r,ps)]
    for M in sorted(set(Ms[(len(Ms)-1)*i//5] for i in range(6))):
        G=gs_list(M,r); cnt={}; big={}
        for a in G:
            b=min(d for d in divisors(factor(a,ps)) if 2*n*d>M); c=a//b
            if b>=2*n: big[b]=b//min(factor(b,ps))
            else:
                for x in set((b,c)):
                    if 2*n*x>M and x*n>M: cnt[x]=cnt.get(x,0)+1
        for v in sorted(cnt,key=lambda v:-cnt[v])[:6]:
            nv+=1; assert v*v>M and cnt[v]<=M//v
            for k in sorted(set((M//v+1,(M//v+1+n)//2,n))):
                if k>n or v*k<=M: continue
                pool=[b for b in big if b*k>M]
                if not pool: continue
                fams=[pool if len(pool)<=40 else rnd.sample(pool,40)]
                fams+=[rnd.sample(pool,min(len(pool),rnd.randint(1,8))) for _ in range(6)]
                fams.append(sorted(pool,key=lambda b:-math.gcd(b,v)*M//b)[:6])
                fams.append(sorted(pool)[:5])
                for fam in fams:
                    s={b:big[b] for b in fam}; Y=sum(M/b for b in fam); rr=len(fam)
                    assert sum(s.values())>=rr**1.5*math.sqrt(M/Y)-1e-9          # Jensen step
                    for b in fam:
                        g=math.gcd(b,v); assert g<=s[b] and v%b and (M/b)/v<k*k/M
                    L=v
                    for b in fam[:6]: L=math.lcm(L,b)
                    for X in (0,-1,L-1-M//2,L-M,rnd.randrange(10**9),v*rnd.randrange(10**6)):
                        Sv=set(mult(v,X,M)); Sb={b:set(mult(b,X,M)) for b in fam}
                        for b in fam: assert len(Sv&Sb[b])<=1+math.gcd(b,v)*(M/b)/v+1e-9
                        U=set(Sv)
                        for b in fam: U|=Sb[b]
                        rhs=min(k,len(Sv)+sum(len(Sb[b])-s[b]+1 for b in fam)); tests+=1
                        if len(U)<rhs: bad+=1; print("XV FAIL",n,M,v,k,fam,X)
                        if minsl is None or len(U)-rhs<minsl: minsl=len(U)-rhs
                        pairs=sum(len(Sv&Sb[b]) for b in fam)+sum(len(Sb[fam[i]]&Sb[fam[j]]) for i in range(rr) for j in range(i))
                        if pairs<=sum(s[b]-1 for b in fam): bonf_ok+=1
                        else: bonf_no+=1
print("values v",nv,"tests",tests,"conclusion failures",bad,"min slack",minsl,"| Bonferroni spare inequality held",bonf_ok,"not",bonf_no)
