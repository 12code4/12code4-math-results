import numpy as np, fast, map19
keys=['X6','XV6','D1','D2c','D2n5','CNT','S1','Ch','P2','l01']
rows={}
for line in open('map_077_real.tsv'):
    if line.startswith('#'): continue
    p=line.rstrip('\n').split('\t')
    if len(p)<8: continue
    rows[int(p[0])]=(int(p[1]),int(p[2]),dict(zip(keys,map(int,p[7].split()))))
fast.TG=np.round(np.arange(101,2001)/100.0,2); fast.LG=[i/20 for i in range(21)]
for n in [30,60,100,200,300,400,500,600,800,1000,1200,1280]:
    Mlo,Mup,th=rows[n]
    new={t: map19.bis(lambda M: fast.find(t,n,M,False) is not None, Mlo, Mup-1) for t in fast.TYPES}
    print(n, {t:(th[t],new[t], '%.4f->%.4f'%(th[t]/n/n,new[t]/n/n)) for t in ['XV6','D2n5'] })
