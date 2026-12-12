# hall19: count feasible M (M in GS(M; 2n-2), lab's is_gs) in the open region of map_077_real.tsv,
# for every n = 15 (mod step) in [15, 1287]; per n all M in [ceil(c n^2), close) are tested (no sampling in M).
import sys, gsfast, gscore
import numpy as np
from multiprocessing import Pool
from fractions import Fraction as F
fn, step = sys.argv[1], int(sys.argv[2])
keys = ['X6','XV6','D1','D2c','D2n5','CNT','S1','Ch','P2','l01']
rows = {}
for line in open(fn):
    if line.startswith('#'): continue
    p = line.rstrip('\n').split('\t')
    if len(p) < 8: continue
    rows[int(p[0])] = (int(p[1]), int(p[2]), dict(zip(keys, map(int, p[7].split()))))
gsfast.tables(1400000)
def work(n):
    Mlo, Mup, th = rows[n]
    close = min(Mup, max(th[k] for k in keys[:6])); cnt_thr = min(Mup, th['CNT'])
    r = 2*n-2; ps = gscore.primes_upto(r)
    lo9 = -((-9*n*n)//10)
    out = dict(n=n, open77=0, feas77=0, feasCNT77=0, open90=0, feas90=0, feasCNT90=0)
    if close <= Mlo: return out
    Ms = np.arange(Mlo, close)
    L = gsfast.LPF[Mlo:close]; O = gsfast.OM[Mlo:close]
    cand = Ms[(L <= r) & (O >= 3)]
    for M in cand:
        M = int(M)
        if gscore.is_gs(M, M, r, ps):
            out['feas77'] += 1
            if M < cnt_thr: out['feasCNT77'] += 1
            if M >= lo9:
                out['feas90'] += 1
                if M < cnt_thr: out['feasCNT90'] += 1
    out['open77'] = close - Mlo; out['open90'] = max(0, close - max(lo9, Mlo))
    return out
if __name__ == '__main__':
    ns = [n for n in sorted(rows) if (n - 15) % step == 0]
    with Pool(4) as pool:
        res = pool.map(work, ns, chunksize=1)
    for o in res: print('\t'.join(str(o[k]) for k in ['n','open77','feas77','feasCNT77','open90','feas90','feasCNT90']))
