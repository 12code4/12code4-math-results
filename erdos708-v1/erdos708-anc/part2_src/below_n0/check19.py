# hall19 checks on map_077_real.tsv (sampled; float search):
#  (1) monotonicity in M: for 40 random n and each type, 30 random M in (thr, Mup) all pass; 30 random M in [Mlo, thr) all fail
#  (2) grid sensitivity: at M = thr - 1, a finer/wider grid (T = 1.01..20.00 step 0.01, lam step 1/20) still fails
#  (3) counting: same monotonicity test with exact cnt.ok
import random, numpy as np
import fast, cnt
random.seed(19)
keys=['X6','XV6','D1','D2c','D2n5','CNT','S1','Ch','P2','l01']
rows={}
for line in open('map_077_real.tsv'):
    if line.startswith('#'): continue
    p=line.rstrip('\n').split('\t')
    if len(p)<8: continue
    rows[int(p[0])]=(int(p[1]),int(p[2]),dict(zip(keys,map(int,p[7].split()))))
ns=random.sample(sorted(rows),40)
bad_mono=0; tests=0; bad_grid=0; gtests=0
TG0, LG0 = fast.TG, fast.LG
for n in ns:
    Mlo,Mup,th=rows[n]
    for t in fast.TYPES+['CNT']:
        thr=th[t]
        f=(lambda M: cnt.ok(n,M)[0]) if t=='CNT' else (lambda M: fast.find(t,n,M,False) is not None)
        for M in random.sample(range(thr,Mup),min(30,max(0,Mup-thr))):
            tests+=1; bad_mono+= (not f(M))
        for M in random.sample(range(Mlo,thr),min(30,max(0,thr-Mlo))):
            tests+=1; bad_mono+= f(M)
        if t!='CNT' and thr>Mlo and thr<Mup:
            fast.TG=np.round(np.arange(101,2001)/100.0,2); fast.LG=[i/20 for i in range(21)]
            gtests+=1; bad_grid+= f(thr-1)
            fast.TG, fast.LG = TG0, LG0
print('monotonicity tests',tests,'violations',bad_mono,'| wider-grid tests at thr-1',gtests,'passes found',bad_grid)
