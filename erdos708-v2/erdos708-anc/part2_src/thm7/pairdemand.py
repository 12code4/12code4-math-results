# hall9, Goal C data: below M = n^2, does the GS demand of a pair of small values fit its supply?
# For GS(M;2n-2): N(V) = number of hard-piece instances (over ALL of GS, so an upper bound for any A) whose value is in V.
# Supply lower bound: Bonferroni  floor(M/v)+floor(M/w)-ceil(M/lcm)  (for v|w: floor(M/v)).
# Reports, per (n, M): #small values, the worst pair (min supply - min(N, n + d)) where d = #elements with both pieces in V,
# and the worst pair for the crude count n + d used by Prop V (which fails below C = 1).
import sys, math
from fractions import Fraction as F
sys.path.insert(0,'..')
from gscore import gs_list, is_gs, primes_upto, factor, divisors
LO=F(sys.argv[1]); HI=F(sys.argv[2]); ns=[int(x) for x in sys.argv[3].split(',')]; nM=int(sys.argv[4])
tot=0; badc=0; badg=0
for n in ns:
    r=2*n-2; ps=primes_upto(r)
    Ms=[M for M in range(math.ceil(LO*n*n),math.ceil(HI*n*n)) if is_gs(M,M,r,ps)]
    for M in sorted(set(Ms[(len(Ms)-1)*i//max(1,nM-1)] for i in range(nM))):
        tau=F(M,2*n); G=gs_list(M,r); inst={}; dbl={}
        for a in G:
            b=min(d for d in divisors(factor(a,ps)) if d>tau); c=a//b
            hs=[x for x in (b,c) if x>tau and x<2*n]
            for x in hs: inst[x]=inst.get(x,0)+1
            if len(hs)==2: dbl[(min(hs),max(hs))]=dbl.get((min(hs),max(hs)),0)+1
        vs=sorted(inst); worstG=None; worstC=None
        for i,v in enumerate(vs):
            for w in vs[i+1:]:
                tot+=1
                sup=M//v if w%v==0 else M//v+M//w-(-(-M//math.lcm(v,w)))
                d=dbl.get((v,v),0)+dbl.get((v,w),0)+dbl.get((w,w),0)
                demand=min(inst[v]+inst[w], n+d)      # true GS demand (capped by |A| <= n)
                crude=n+min(n,d)
                if sup<demand: badg+=1
                if sup<crude: badc+=1
                if worstG is None or sup-demand<worstG[0]: worstG=(sup-demand,v,w,inst[v],inst[w],sup)
                if worstC is None or sup-crude<worstC[0]: worstC=(sup-crude,v,w,sup)
        print(f"n {n} M {M} M/n^2 {float(M/n/n):.3f} |GS| {len(G)} small values {len(vs)} worst(sup-GSdemand,v,w,Nv,Nw,sup) {worstG} worst(sup-(n+d)) {worstC}",flush=True)
print("pairs",tot,"pairs with supply < GS demand",badg,"pairs with supply < n+d",badc)
