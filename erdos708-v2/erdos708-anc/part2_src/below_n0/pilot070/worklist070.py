# Work list for the c = 0.7 band below the band's n0 (S30: n0 = 479): every n in [15, 478], every M with
# ceil(0.7 n^2) <= M <= ceil(0.77 n^2) - 1 (M >= 0.77 n^2 is closed for every n, S28) and M in GS(M; 2n-2) (lab's is_gs,
# gsfast prefilter as in pilot090/worklist.py), with the bitmask of violator types NOT closed at (n, M) by a proof row.
# Output format = what cert.c reads: "n<TAB>M<TAB>mask"; mask-0 lines are dropped.
# bits (as in cert.c): 1 X6 (V empty), 2 XV (V={v}, v^2>M), 4 D1 (V={v}, v^2<=M), 8 D2c (V={v,w}, v|w),
#                      16 D2n (antichain pair), 32 CNT (|V| >= 3).
# Closure of type t at (n, M) <=> M >= thr_t(n); closure is an up-set in M (proved monotonicity of every row used), and
# every threshold below is a point where the row's condition is CERTIFIED (interval arithmetic or exact integers):
#   X6        : map19.py row at c = 7/10, mode real (S23 form; float bisection, pass certified by ival.py).
#   XV        : n >= 109: XV7 (S29: holds for every n >= 109 at c = 0.7, monotone in M) -> closed on the whole band;
#               n < 109: map19 XV6 (S23 form).
#   D1        : min(map19 D1 (S23 + S1), least M with S1 and D1L (S30, checker A certified at M0 = M)).
#   D2c       : min(map19 D2c (S23 + Ch), least M with Ch and D2cL).
#   D2n       : min(map19 D2n5 (S23 + Ch, P2), least M with HSL and D2nL).
#   CNT (m>=3): S30 split.  k >= n+2: Prop LOC, proved only for n >= 100 (S30 4.4) -> for n < 100 the bit stays open.
#               k <= n+1: 2M >= n(n+3) (Lemma D3 -> D <= 1), HSL, Ch, K4 (71M >= 20(2n-1)(n+15)), D2cL, D2nL, D3L.
#               S23/S27 counting rows (TRI, l01) are NOT used: they need c > 16/21.
# The D_qL thresholds are found by bisection (assumes nothing: the returned M is always a certified pass, so only
# conservativeness depends on monotonicity of the test); each one that is used (i.e. below the S23 value) is re-certified
# by the independent checker B (d3l_B.py, mpmath intervals) at the same grid point (T, lam); a B failure keeps the type open.
# usage: worklist070.py out.tsv thr.tsv [nlo nhi nproc]
import os, sys, time
from fractions import Fraction as F
sys.dont_write_bytecode = True
ROOT = os.environ.get('ERDOS708', '/path/to/erdos-708'); os.environ['ERDOS708'] = ROOT
sys.path.insert(0, ROOT + '/src/hall_dec3/below_n0'); sys.path.insert(1, ROOT + '/src/hall_dec3/band070')
sys.path.insert(2, ROOT + '/src/hall_dec3')
import numpy as np
import map19, gsfast, gscore
import d3l_A as A, d3l_B as B
from multiprocessing import Pool
CLO, CHI = F(7, 10), F(77, 100)
NXV7 = 109                                   # S29 table: XV7 at c = 0.7
def ceilF(x): return -((-x.numerator) // x.denominator)
def setB(name):
    B.RN = name; (B.Q, B.DM, B.UQ, B.EQ, B.KEX, B.CV, B.KAP, B.VVT, B.YCAP, B.KC, B.YMQ) = B.ROWS[name]
_used = {}
def row_ok(name, n, M):
    """certified pass of row `name` at M0 = M (checker A); remembers the grid point."""
    A.setrow(name); c = F(M, n * n)
    for TL in A.fl_cands(c, n, maxc=4):
        if A.check(c, n, n, *TL)[0]: _used[(name, n, M)] = TL; return True
    return False
def S1(n, M): return M * M >= 2 * n * (2 * n - 1) ** 2
def Ch(n, M): return M ** 3 >= (2 * n) ** 3 * (2 * n - 1) ** 2
def HSL(n, M): return M ** 3 >= 2 * n * (2 * n - 1) ** 4 and M * M >= 8 * n * (2 * n - 1) ** 2
def K4(n, M): return 71 * M >= 20 * (2 * n - 1) * (n + 15)
def D3lem(n, M): return 2 * M >= n * (n + 3)
TESTS = {
    'D1': (lambda n, M: S1(n, M) and row_ok('D1L', n, M), ['D1L']),
    'D2c': (lambda n, M: Ch(n, M) and row_ok('D2cL', n, M), ['D2cL']),
    'D2n': (lambda n, M: HSL(n, M) and row_ok('D2nL', n, M), ['D2nL']),
    'CNT': (lambda n, M: n >= 100 and D3lem(n, M) and HSL(n, M) and Ch(n, M) and K4(n, M)
            and row_ok('D2cL', n, M) and row_ok('D2nL', n, M) and row_ok('D3L', n, M), ['D2cL', 'D2nL', 'D3L'])}
def bis(test, lo, hi):
    if test(lo): return lo
    if not test(hi): return hi + 1
    a, b = lo, hi
    while b - a > 1:
        m = (a + b) // 2
        if test(m): b = m
        else: a = m
    return b
def Bok(name, n, M):
    setB(name); T, lam = _used[(name, n, M)]
    return B.check(F(M, n * n), n, T, lam)
KEYS = ['X6', 'XV', 'D1', 'D2c', 'D2n', 'CNT']
def work(n):
    t0 = time.time(); _used.clear()
    Mlo = ceilF(CLO * n * n); Mhi = ceilF(CHI * n * n) - 1
    mp = map19.row((CLO, n, 'real'))['thr']
    th = {'X6': mp['X6'], 'XV': Mlo if n >= NXV7 else mp['XV6']}
    old = {'D1': mp['D1'], 'D2c': mp['D2c'], 'D2n': mp['D2n5'], 'CNT': Mhi + 1}
    src = {}; bchk = []
    for k, (f, rows) in TESTS.items():
        m = bis(lambda M: f(n, M), Mlo, Mhi)
        if m < old[k] and m <= Mhi:
            okB = all(Bok(r, n, m) for r in rows)        # independent re-certification of the closing point
            bchk.append('%s@%d:%s' % (k, m, 'ok' if okB else 'FAIL'))
            if not okB: m = old[k]
        if m < old[k]: th[k] = m; src[k] = 'S30'
        else: th[k] = old[k]; src[k] = 'S23' if k != 'CNT' else 'open'
        if th[k] > Mhi: src[k] = 'open'
    r = 2 * n - 2; ps = gscore.primes_upto(r)
    L = gsfast.LPF[Mlo:Mhi + 1]; O = gsfast.OM[Mlo:Mhi + 1]; Ms = np.arange(Mlo, Mhi + 1)
    feas = [int(M) for M in Ms[(L <= r) & (O >= 3)] if gscore.is_gs(int(M), int(M), r, ps)]
    out = []
    for M in feas:
        mask = sum(1 << i for i, k in enumerate(KEYS) if M < th[k])
        if mask: out.append((M, mask))
    info = '%d\t%d\t%d\t%d\t%d\t%s\t%s\t%s\t%.1f' % (n, Mlo, Mhi, len(feas), len(out), ' '.join(str(min(th[k], Mhi + 1)) for k in KEYS),
           ','.join('%s:%s' % kv for kv in src.items()), ';'.join(bchk) or '-', time.time() - t0)
    return n, out, info
if __name__ == '__main__':
    outf, thrf = sys.argv[1], sys.argv[2]
    nlo, nhi, npr = (int(sys.argv[3]), int(sys.argv[4]), int(sys.argv[5])) if len(sys.argv) > 5 else (15, 478, 2)
    gsfast.tables(ceilF(CHI * nhi * nhi) + 10)
    with Pool(npr) as pool, open(outf, 'w') as f, open(thrf, 'w') as g:
        g.write('# n Mlo Mhi feasible listed  thresholds (least closed M, Mhi+1 = open on the whole band) %s  source  B-recheck  sec\n' % ' '.join(KEYS))
        for n, out, info in pool.imap(work, range(nlo, nhi + 1)):
            for M, mask in out: f.write('%d\t%d\t%d\n' % (n, M, mask))
            g.write(info + '\n'); g.flush()
