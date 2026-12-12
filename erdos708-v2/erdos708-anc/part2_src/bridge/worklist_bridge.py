# Bridge work lists (JOURNAL Entry Q1 s.4, item (ii)): the (n, M) of every dense band in [0.6 n^2, n^2) at which M is NOT
# in GS(M; 2n-2) ("infeasible" M, skipped by the band work lists, which list only M in GS(M; 2n-2)), with the same
# per-type masks as the band lists (bit k set iff M < thr_k(n), thresholds from the band's own threshold files).
# At every listed M one has M < (2n-1)^2, so M in GS(M; 2n-2) <=> LPF(M) <= 2n-2 and Omega(M) >= 3 (a factorization
# M = u v with u, v >= 2n-1 is impossible); the script asserts M < (2n-1)^2.  The complement of this test inside each
# band segment is exactly the band's existing work list (counts asserted against the threshold files' "listed" column
# where it exists, and against the known list sizes otherwise).
# Bands (segment, thresholds):
#   055 : 11/20 <= M/n^2 < 3/5, n <= 473, thr055.tsv (= work055 restricted to n <= 473)
#   060 : 3/5 <= M/n^2 < 13/20, thr060.tsv with X6, CNT from lower060/recount060_thr.tsv (= work060y)
#   065 : 13/20 .. 2/3, thr065.tsv with X6, CNT from recount065_thr.tsv (= work065y)
#   067 : 2/3 .. 7/10, thr067.tsv (= work067)        070 : 7/10 .. 77/100, thr070v.tsv (= work070v)
#   077 : 77/100 .. 9/10, below close of unclosed_077.tsv, masks from map_077_real.tsv (= work077 below 0.9 n^2)
#   090 : 9/10 .. 1, below close of unclosed_090.tsv, masks from map_077_real.tsv (= work090 below n^2)
# Output (cert.c / cert2.c format): n<TAB>M<TAB>mask, mask-0 lines dropped (counted).
# usage: worklist_bridge.py band out.tsv
import sys, numpy as np
R = '/path/to/erdos-708/results/hall_dec3/'
def rd(f): return [l.rstrip('\n').split('\t') for l in open(R + f) if not l.startswith('#')]
def cl(a, b, n): return -(-a * n * n // b)
BANDS = {'055': ((11, 20), (3, 5), 'band055/thr055.tsv', None, 482022),     # n <= 473 only (n >= 474: VVu rows, Entry 280)
         '060': ((3, 5), (13, 20), 'below_n0/pilot060/thr060.tsv', 'lower060/recount060_thr.tsv', 121825),
         '065': ((13, 20), (2, 3), 'below_n0/pilot060/thr065.tsv', 'lower060/recount065_thr.tsv', 26252),
         '067': ((2, 3), (7, 10), 'below_n0/pilot067/thr067.tsv', None, 156034),
         '070': ((7, 10), (77, 100), 'below_n0/pilot067/thr070v.tsv', None, 166377),
         '077': ((77, 100), (9, 10), 'below_n0/unclosed_077.tsv', None, None),
         '090': ((9, 10), (1, 1), 'below_n0/unclosed_090.tsv', None, None)}
KEYS = ['X6', 'XV6', 'D1', 'D2c', 'D2n5', 'CNT']
def rows(band):
    (a, b), (p, q), f, rec, _ = BANDS[band]
    out = []
    if band in ('077', '090'):
        mp = {}
        for r in rd('below_n0/map_077_real.tsv'):
            if len(r) >= 8: mp[int(r[0])] = [int(x) for x in r[7].split()[:6]]
        for r in rd(f):
            n = int(r[0]); assert int(r[1]) == cl(a, b, n)
            out.append((n, cl(a, b, n), min(int(r[2]), cl(p, q, n)), mp[n]))
    else:
        rc = {int(r[0]): [int(x) for x in r[4].split()] for r in rd(rec)} if rec else {}
        for r in rd(f):
            n = int(r[0]); th = [int(x) for x in r[5].split()]
            if band == '055' and n > 473: continue
            assert int(r[1]) == cl(a, b, n) and int(r[2]) == cl(p, q, n) - 1
            if n in rc: th[0], th[5] = rc[n]
            out.append((n, cl(a, b, n), cl(p, q, n), th))
    return out
if __name__ == '__main__':
    band, outf = sys.argv[1], sys.argv[2]
    rs = rows(band); N = max(hi for _, _, hi, _ in rs) + 10
    LPF = np.zeros(N + 1, np.int64); OM = np.zeros(N + 1, np.int64)
    for x in range(2, N + 1):
        if LPF[x] == 0:
            LPF[x::x] = x; y = x
            while y <= N: OM[y::y] += 1; y *= x
    nin = nout = nzero = 0; fchk = []
    with open(outf, 'w') as f:
        for n, lo, hi, th in rs:
            hi = min(hi, max(th) if band not in ('077', '090') else hi)
            if hi <= lo: continue
            r = 2 * n - 2; assert hi - 1 < (2 * n - 1) ** 2
            Ms = np.arange(lo, hi); feas = (LPF[lo:hi] <= r) & (OM[lo:hi] >= 3)
            nin += int(feas.sum())
            Mi = Ms[~feas]; mask = np.zeros(len(Mi), np.int64)
            for i in range(6): mask |= (Mi < th[i]).astype(np.int64) << i
            nzero += int((mask == 0).sum()); keep = mask > 0; nout += int(keep.sum())
            f.write(''.join('%d\t%d\t%d\n' % (n, M, k) for M, k in zip(Mi[keep].tolist(), mask[keep].tolist())))
            if band == '090' and hi < cl(1, 1, n): fchk.append((n, int(feas.sum())))
    exp = BANDS[band][4]
    print('band %s: feasible in segment %d (expected %s), infeasible listed %d, infeasible with mask 0 dropped %d'
          % (band, nin, exp, nout, nzero))
    if exp is not None: assert nin == exp
    if band == '090':   # where the 0.9 band closes below n^2, the segment is all of [0.9 n^2, close): compare #feasible
        uf = {int(r[0]): int(r[6]) for r in rd('below_n0/unclosed_090.tsv')}
        bad = [(n, k, uf[n]) for n, k in fchk if k != uf[n]]
        print('090 feasible-count check on %d n (segment = whole open interval): %d mismatches %s' % (len(fchk), len(bad), bad[:5]))
        assert not bad
