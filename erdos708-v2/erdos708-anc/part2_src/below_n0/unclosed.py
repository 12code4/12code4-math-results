# per-n unclosed interval [ceil(c n^2), close) from map19 output, for c in {0.77, 0.9}; also joins feasible counts
import sys
from fractions import Fraction as F
keys=['X6','XV6','D1','D2c','D2n5','CNT','S1','Ch','P2','l01']
feas={}
for line in open('feas_all.tsv'):
    p=list(map(int,line.split())); feas[p[0]]=p
for c,tag,fi in ((F(77,100),'077',2),(F(9,10),'090',5)):
    out=open('unclosed_%s.tsv'%tag,'w')
    out.write('# n\tM_lo=ceil(c n^2)\tclose (first closed M)\tM_up (earlier theorems)\tup_src\t#M open\t#feasible M open\tclose/n^2\tbinding types (types failing at close-1)\n')
    for line in open('map_077_real.tsv'):
        if line.startswith('#'): continue
        p=line.rstrip('\n').split('\t')
        if len(p)<8: continue
        n,Mup=int(p[0]),int(p[2]); th=dict(zip(keys,map(int,p[7].split())))
        Mlo=-((-c.numerator*n*n)//c.denominator)
        close=min(Mup,max(th[k] for k in keys[:6]))
        if close<=Mlo: continue
        bind=[k for k in keys[:6] if th[k]>=close]
        out.write('%d\t%d\t%d\t%d\t%s\t%d\t%d\t%.4f\t%s\n'%(n,Mlo,close,Mup,p[3],close-Mlo,feas[n][fi],close/n/n,','.join(bind) or 'Mup'))
    out.close()
