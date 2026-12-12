# How large can d be on real data? For GS(M;2n-2), 4/3 n^2 <= M < 32/21 n^2: number of small values m_all and of
# "doubles" (elements with both pieces hard), compared with the thresholds 120 / 210 / n used in Prop V''.
import sys, math
from fractions import Fraction as F
sys.path.insert(0,'..')
from gscore import gs_list, is_gs, primes_upto, factor, divisors
for n in [int(x) for x in sys.argv[1].split(',')]:
    r=2*n-2; ps=primes_upto(r)
    Ms=[M for M in range(math.ceil(F(4,3)*n*n),math.ceil(F(32,21)*n*n)) if is_gs(M,M,r,ps)]
    best=(0,0,0)
    for M in Ms[::max(1,len(Ms)//12)]:
        tau=F(M,2*n); small=set(); dbl=0
        for a in gs_list(M,r):
            b=min(d for d in divisors(factor(a,ps)) if d>tau); c=a//b
            hs=[x for x in (b,c) if x>tau]; small.update(x for x in hs if x<2*n); dbl+=len(hs)==2
        best=max(best,(dbl,len(small),M))
    print("n",n,"#M",len(Ms[::max(1,len(Ms)//12)]),"max #doubles",best[0],"(#small values",best[1],"at M",best[2],")",flush=True)
