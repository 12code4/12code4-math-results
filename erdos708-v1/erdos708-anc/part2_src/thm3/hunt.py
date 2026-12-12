# Targeted hunt for a joint hard-piece Hall failure: one heavy small value v (all elements having piece v) + big-beta elements,
# and heavy pairs v,2v / v,w with large gcd; windows aligned to give S(v) its minimum and to align big betas.
# usage: hunt.py LO HI nlist step
import sys, random, math
sys.path.insert(0,'..')
from gscore import gs_list, is_gs, primes_upto, factor, divisors
from fractions import Fraction as F
from real2k import kuhn, mult
LO=F(sys.argv[1]); HI=F(sys.argv[2]); ns=[int(x) for x in sys.argv[3].split(',')]; step=int(sys.argv[4])
rnd=random.Random(9); tests=0; fails=0; minspare=10**9
for n in ns:
    r=2*n-2; ps=primes_upto(r); nM=0
    Ms=[M for M in range(math.ceil(LO*n*n),math.ceil(HI*n*n)) if is_gs(M,M,r,ps)][::step]
    for M in Ms:
        nM+=1
        G=gs_list(M,r); tau=F(M,2*n); info={}
        for a in G:
            b=min(d for d in divisors(factor(a,ps)) if d>tau); info[a]=(b,a//b)
        hard=lambda a:[x for x in info[a] if x>tau]
        others=[a for a in G if a!=M]
        bigb=sorted([a for a in others if info[a][0]>=2*n],key=lambda a:info[a][0])
        cnt={}
        for a in others:
            for x in set(hard(a)):
                if x<2*n: cnt.setdefault(x,[]).append(a)
        fams=[]
        top=sorted(cnt,key=lambda v:-len(cnt[v])/ (M//v))[:6]
        for v in top:
            l=cnt[v][:n-1]; fams.append((v,l+bigb[:n-1-len(l)]))
            l=rnd.sample(cnt[v],min(len(cnt[v]),n-1)); fams.append((v,l+rnd.sample(bigb,min(len(bigb),n-1-len(l)))))
            for w in cnt:
                if w!=v and (w%v==0 or v%w==0 or math.gcd(v,w)*3>=min(v,w)):
                    l=list(dict.fromkeys(cnt[v]+cnt[w])); l=rnd.sample(l,min(len(l),n-1)); fams.append((v*w//math.gcd(v,w),l+bigb[:n-1-len(l)]))
        for v,fam in fams:
            A=[M]+fam; pcs=[x for a in A for x in hard(a)]
            P=v
            for x in sorted(set(pcs)):
                if P<10**40: P=P*x//math.gcd(P,x)
            for X in [P,P-M-1+v//2,P-1,P-1-M//2,P-M,v*rnd.randrange(10**6)]:
                tests+=1
                m=kuhn([mult(x,X,M) for x in pcs])
                if m<len(pcs):
                    fails+=1; print("FAIL n",n,"M",M,"M/n^2 %.3f"%(M/n/n),"A",sorted(A),"X",X,"matched",m,"of",len(pcs),flush=True)
    print("n",n,"Ms",nM,"cum tests",tests,"fails",fails,flush=True)
print("hunt",float(LO),float(HI),"tests",tests,"fails",fails)
