# Work list for the c = 0.9 pilot: every n with an open interval in unclosed_090.tsv, every M in [ceil(0.9 n^2), close)
# with M in GS(M; 2n-2) (lab's is_gs), and the bitmask of Theorem-10 types NOT closed at (n, M) by the S24 map
# (map_077_real.tsv thresholds; type t closed at M iff M >= thr_t(n), by the proved monotonicity in M).
# bits: 1 X6 (V empty), 2 XV6 (V={v}, v^2>M), 4 D1 (V={v}, v^2<=M), 8 D2c (V={v,w}, v|w), 16 D2n5 (antichain pair), 32 CNT (|V|>=3)
import os, sys, numpy as np
sys.dont_write_bytecode = True
ROOT = os.environ.get('ERDOS708', '/path/to/erdos-708')
sys.path.insert(0, ROOT + '/src/hall_dec3/below_n0'); os.environ['ERDOS708'] = ROOT
import gsfast, gscore
from multiprocessing import Pool
RES = ROOT + '/results/hall_dec3/below_n0/'
keys = ['X6', 'XV6', 'D1', 'D2c', 'D2n5', 'CNT', 'S1', 'Ch', 'P2', 'l01']
thr = {}
for line in open(RES + 'map_077_real.tsv'):
    if line.startswith('#'): continue
    p = line.rstrip('\n').split('\t')
    if len(p) < 8: continue
    thr[int(p[0])] = dict(zip(keys, map(int, p[7].split())))
rows = []
for line in open(RES + 'unclosed_090.tsv'):
    if line.startswith('#'): continue
    p = line.split('\t'); rows.append((int(p[0]), int(p[1]), int(p[2]), int(p[6])))
gsfast.tables(1200000)
def work(row):
    n, Mlo, close, nfeas = row
    r = 2 * n - 2; ps = gscore.primes_upto(r); th = thr[n]
    Ms = np.arange(Mlo, close); L = gsfast.LPF[Mlo:close]; O = gsfast.OM[Mlo:close]
    out = []
    for M in Ms[(L <= r) & (O >= 3)]:
        M = int(M)
        if gscore.is_gs(M, M, r, ps):
            mask = sum(1 << i for i, k in enumerate(keys[:6]) if M < th[k])
            out.append((M, mask))
    assert len(out) == nfeas, (n, len(out), nfeas)
    return n, out
if __name__ == '__main__':
    with Pool(4) as pool:
        with open('work090.tsv', 'w') as f:
            for n, out in pool.imap(work, rows, chunksize=4):
                for M, mask in out: f.write('%d\t%d\t%d\n' % (n, M, mask))
