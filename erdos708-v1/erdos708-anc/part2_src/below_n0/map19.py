# hall19: per-n map of which (n, M) with c n^2 <= M < M_up(n) are closed by Theorem 10's proven sufficient
# conditions evaluated at the actual integer pair (n, M).
#  - types X6, XV6, D1(+S1), D2c(+Ch), D2n5(+Ch,P2): real form at (n, M) [mode 'real'] or with the integer floors
#    the proofs give [mode 'exact']; for each type the closed M form an up-set in M in mode 'real' (hall17/hall18
#    monotonicity in M at fixed n, (T, lam) fixed), so the threshold is found by bisection on float64 search and the
#    pass at the threshold is CERTIFIED by ival.py (exact interval arithmetic).
#  - counting row (cnt.py, exact integers), monotone in M (hall18 3.4); bisection, every evaluation exact.
# For mode 'exact' the bisection result is a candidate; check19.py verifies it M by M on samples.
# usage: map19.py c nlo nhi mode nproc  -> one line per n (tab separated), to stdout
import sys, time
from fractions import Fraction as F
from multiprocessing import Pool
from common import mup, ceilF
import fast, ival, cnt
TYPES = fast.TYPES
def ftest(typ, n, M, ex): return fast.find(typ, n, M, ex) is not None
def bis(test, lo, hi):
    """least M in [lo, hi] with test(M) (assumed monotone), or hi + 1."""
    if hi < lo: return lo
    if test(lo): return lo
    if not test(hi): return hi + 1
    a, b = lo, hi
    while b - a > 1:
        m = (a + b) // 2
        if test(m): b = m
        else: a = m
    return b
def certify(typ, n, M, ex, Mup):
    """first M' >= M (up to M + 200) where a float pass is certified True by intervals; returns (M', T, lam)."""
    for Mc in range(M, min(M + 200, Mup)):
        r = fast.find(typ, n, Mc, ex)
        if r is None: continue
        T, lam = r
        if ival.cond(typ, n, Mc, F(str(T)), F(str(lam)) if lam is not None else F(0), ex) is True: return (Mc, T, lam)
    return None
def poly_thr(n, lo, hi, f):
    return bis(lambda M: f(n, M), lo, hi)
def row(args):
    c, n, mode = args; ex = (mode == 'exact')
    t0 = time.time()
    Mlo = ceilF(c * n * n); Mup, src, C = mup(n)
    out = dict(n=n, Mlo=Mlo, Mup=Mup, src='%s:%s' % (src, C))
    if Mlo >= Mup:
        out['open'] = 0; out['thr'] = {}; return out
    thr = {}
    for typ in TYPES:
        m = bis(lambda M: ftest(typ, n, M, ex), Mlo, Mup - 1)
        if m < Mup:
            cc = certify(typ, n, m, ex, Mup)
            m = cc[0] if cc else Mup
        thr[typ] = m
    thr['CNT'] = bis(lambda M: cnt.ok(n, M)[0], Mlo, Mup - 1)
    for s in ('S1', 'Ch', 'P2'):
        thr[s] = bis(lambda M: ival.side(n, M)[s], Mlo, Mup - 1)
    thr['l01'] = bis(lambda M: 3 * M >= 2 * n * (n + 1) and 21 * M >= 16 * n * (n + 6), Mlo, Mup - 1)
    close = max(thr[t] for t in TYPES + ['CNT'])
    out['thr'] = thr; out['close'] = min(close, Mup); out['open'] = max(0, min(close, Mup) - Mlo)
    out['bind'] = [t for t in TYPES + ['CNT'] if thr[t] == close]
    out['sec'] = time.time() - t0
    return out
if __name__ == '__main__':
    c = F(sys.argv[1]); lo, hi = int(sys.argv[2]), int(sys.argv[3]); mode = sys.argv[4]; npr = int(sys.argv[5])
    keys = TYPES + ['CNT', 'S1', 'Ch', 'P2', 'l01']
    print('# c=%s mode=%s  columns: n Mlo Mup src open close/n^2 bind  thresholds(M) for %s' % (c, mode, ' '.join(keys)), flush=True)
    with Pool(npr) as pool:
        for o in pool.imap(row, [(c, n, mode) for n in range(lo, hi + 1)]):
            n = o['n']
            if not o['thr']:
                print('%d\t%d\t%d\t%s\t0\t-\t-' % (n, o['Mlo'], o['Mup'], o['src']), flush=True); continue
            th = o['thr']
            print('%d\t%d\t%d\t%s\t%d\t%.4f\t%s\t%s\t%.1fs' % (n, o['Mlo'], o['Mup'], o['src'], o['open'], o['close'] / n / n,
                  ','.join(o['bind']), ' '.join(str(th[k]) for k in keys), o['sec']), flush=True)
