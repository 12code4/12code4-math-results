# split the open (n, M) of map19 output by which types fail (counts all M, not only feasible M)
import sys
from fractions import Fraction as F
keys=['X6','XV6','D1','D2c','D2n5','CNT','S1','Ch','P2','l01']
for c in (F(77,100), F(9,10)):
    tot=0; onlyD2n=0; cntfail=0; small_n=0; smallV_only=0
    for line in open(sys.argv[1]):
        if line.startswith('#'): continue
        p=line.rstrip('\n').split('\t')
        if len(p)<8: continue
        n,Mup=int(p[0]),int(p[2]); th=dict(zip(keys,map(int,p[7].split())))
        Mlo=-((-c.numerator*n*n)//c.denominator)
        close=min(Mup,max(th[k] for k in keys[:6]))
        if close<=Mlo: continue
        tot+=close-Mlo
        other=min(Mup,max(th[k] for k in ['X6','XV6','D1','D2c','CNT']))
        onlyD2n+=max(0,close-max(Mlo,other))
        cntfail+=max(0,min(close,th['CNT'])-Mlo)
        # open M where the counting row holds (so only |V|<=2 types + big classes fail)
        smallV_only+=max(0,close-max(Mlo,min(Mup,th['CNT'])))
    print('c=%s open %d | only D2n5 fails %d (%.1f%%) | counting fails %d (%.1f%%) | counting holds %d (%.1f%%)'%(c,tot,onlyD2n,100*onlyD2n/tot,cntfail,100*cntfail/tot,smallV_only,100*smallV_only/tot))
