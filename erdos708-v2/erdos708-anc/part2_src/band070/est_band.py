# band070 task 4: estimate of the open (n, M) list for 0.7 n^2 <= M < 0.77 n^2 below the band's n0 (sample of n only).
# Same design as the S24 work lists (pilot090/worklist.py): a pair (n, M) is listed iff M is GS-feasible (lab's is_gs) and
# some violator type is not closed at (n, M); per-type thresholds (least closing M, found by bisection, closure is an
# up-set in M) come from
#   - the lab's map19.py at c = 7/10, mode real (X6, XV6, D1, D2c, D2n5: S23/S26 forms), run as a subprocess, read-only;
#   - XV7 (S29): closes every M >= (2/3) n^2 for n >= 123 (new6a sweep at c = 2/3, rerun in before/);
#   - the band070 rows (checker A at c' = M/n^2): D1L & S1, D2cL & Ch, D2nL & P2L, and for m >= 3:
#     LOC (cntlow/cnt.py loc_block) & D2cL & D2nL & HS2L & D3L & HS3L & K4.
# Float prefilter + checker A per point; bisection assumes the per-point test is monotone in M (an estimate, not a proof).
# usage: est_band.py n1,n2,...   -> one line per n, then totals
import os, sys, subprocess, math, time
from fractions import Fraction as F
sys.dont_write_bytecode = True
ROOT = '/path/to/erdos-708'
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE); sys.path.insert(1, ROOT + '/src/hall_dec3'); sys.path.insert(2, ROOT + '/src/hall_dec3/cntlow')
import d3l_A as A
from gscore import is_gs, primes_upto
import cnt as cntlow
CLO, CHI = F(7, 10), F(77, 100)
def maprow(n):
    env = dict(os.environ, ERDOS708=ROOT, PYTHONDONTWRITEBYTECODE='1')
    out = subprocess.run([sys.executable, 'map19.py', '7/10', str(n), str(n), 'real', '1'], cwd=ROOT + '/src/hall_dec3/below_n0',
                         env=env, capture_output=True, text=True).stdout
    p = [l for l in out.splitlines() if not l.startswith('#')][0].split('\t')
    return dict(zip(['X6', 'XV6', 'D1', 'D2c', 'D2n5', 'CNT', 'S1', 'Ch', 'P2', 'l01'], map(int, p[7].split())))
def row_ok(name, n, M):
    A.setrow(name); c = F(M, n * n)
    return any(A.check(c, n, n, *TL)[0] for TL in A.fl_cands(c, n, maxc=4))
def hs(n, M): return M ** 3 >= 2 * n * (2 * n - 1) ** 4 and M * M >= 8 * n * (2 * n - 1) ** 2      # P2L = HS2L+ = HS3L
def tests(n):
    return {
        'D1': lambda M: M * M >= 2 * n * (2 * n - 1) ** 2 and row_ok('D1L', n, M),
        'D2c': lambda M: M ** 3 >= (2 * n) ** 3 * (2 * n - 1) ** 2 and row_ok('D2cL', n, M),
        'D2n': lambda M: hs(n, M) and row_ok('D2nL', n, M),
        'M3': lambda M: (n >= 100 or cntlow.loc_block(F(M, n * n), n, n)[0]) and hs(n, M)
              and 71 * M >= 20 * (2 * n - 1) * (n + 15) and M ** 3 >= (2 * n) ** 3 * (2 * n - 1) ** 2
              and row_ok('D2cL', n, M) and row_ok('D2nL', n, M) and row_ok('D3L', n, M)}
def bis(test, lo, hi):
    if test(lo): return lo
    if not test(hi): return hi + 1
    a, b = lo, hi
    while b - a > 1:
        m = (a + b) // 2
        if test(m): b = m
        else: a = m
    return b
if __name__ == '__main__':
    ns = [int(x) for x in sys.argv[1].split(',')]; tot = []
    print('# n Mlo Mhi feasible open  thresholds X6 XV D1 D2c D2n M3 (least closing M; Mhi = open to the band top)  binding')
    for n in ns:
        t0 = time.time(); Mlo = -((-CLO.numerator * n * n) // CLO.denominator); Mhi = -((-CHI.numerator * n * n) // CHI.denominator) - 1
        mp = maprow(n); th = {'X6': mp['X6'], 'XV': Mlo if n >= 123 else mp['XV6']}
        for k, f in tests(n).items(): th[k] = bis(f, Mlo, Mhi)
        th['D1'] = min(th['D1'], mp['D1']); th['D2c'] = min(th['D2c'], mp['D2c']); th['D2n'] = min(th['D2n'], mp['D2n5'])
        top = max(th.values()); r = 2 * n - 2; ps = primes_upto(r)
        feas = [M for M in range(Mlo, Mhi + 1) if is_gs(M, M, r, ps)]
        op = sum(1 for M in feas if M < top)
        tot.append((n, len(feas), op))
        print('%d\t%d\t%d\t%d\t%d\t%s\t%s\t%.1fs' % (n, Mlo, Mhi, len(feas), op, ' '.join(str(min(th[k], Mhi + 1)) for k in ('X6', 'XV', 'D1', 'D2c', 'D2n', 'M3')),
              max(th, key=th.get) if top > Mlo else '-', time.time() - t0), flush=True)
    # trapezoid in n over the sample
    s = 0.0
    for (n1, _, o1), (n2, _, o2) in zip(tot, tot[1:]): s += (o1 + o2) / 2 * (n2 - n1)
    print('# sample of %d n; trapezoid estimate of open pairs for n in [%d, %d]: %.0f' % (len(tot), tot[0][0], tot[-1][0], s))
