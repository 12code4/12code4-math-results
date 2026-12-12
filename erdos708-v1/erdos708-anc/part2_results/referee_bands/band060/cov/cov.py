# Referee coverage check of work065y / work060y (item 4).
# Own mask per (n, M) from own row evaluations at the exact (n, M) (rows closed above a certified M0 <= M, by the
# rows' M-monotonicity), bits as cert.c: 1 X6, 2 XV, 4 D1, 8 D2c, 16 D2n, 32 CNT.
#  X6  : X6C (own exact checker) at M0 = thr.
#  XV  : XV7 at M0 = CLO n^2 (REF-2's own checker, rerun at this c, every n >= NXV7) -> whole band; else open.
#  D1  : S1 and D1L ; D2c : Ch and D2cL ; D2n : HSL and D2nL (own exact checker at M0 = thr).
#  CNT : LOC (REF-2 loc.c at (n, M), monotone in M) and 2M >= n(n+3) and HSL and Ch and K4 and K5 and D2cL and D2nL
#        and D3Y (own exact checker).
# usage: cov.py band(065|060) nlo nhi thrcache.tsv
import sys, os, subprocess, time
from fractions import Fraction as F
sys.dont_write_bytecode = True
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE + '/../chk')
import rows, fl, cert
BIN = HERE + '/../bin'
BANDS = {'065': (F(13, 20), F(2, 3)), '060': (F(3, 5), F(13, 20))}

def ceilF(x): return -((-x.numerator) // x.denominator)
def band_range(b, n):
    clo, chi = BANDS[b]
    return ceilF(clo * n * n), ceilF(chi * n * n) - 1

def least(pred, lo, hi):
    """least M in [lo, hi] with pred(M), pred monotone (up-set); hi+1 if none"""
    if not pred(hi): return hi + 1
    if pred(lo): return lo
    a, b = lo, hi            # pred(a) false, pred(b) true
    while b - a > 1:
        m = (a + b) // 2
        if pred(m): b = m
        else: a = m
    return b

CF = {
    'S1': lambda n, M: M ** 2 >= 2 * n * (2 * n - 1) ** 2,
    'Ch': lambda n, M: M ** 3 >= 8 * n ** 3 * (2 * n - 1) ** 2,
    'HSL': lambda n, M: M ** 3 >= 2 * n * (2 * n - 1) ** 4 and M ** 2 >= 8 * n * (2 * n - 1) ** 2,
    'K4': lambda n, M: 71 * M >= 20 * (2 * n - 1) * (n + 15),
    'K5': lambda n, M: 21 * M >= 5 * (2 * n - 1) * (n + 31),
    'split': lambda n, M: 2 * M >= n * (n + 3),
}

def loc_ok(n, M):
    out = subprocess.run([BIN + '/loc'], input='%d %d\n' % (n, M), capture_output=True, text=True).stdout.split()
    assert out[0] == str(n) and out[1] == str(M)
    return out[2] == '1'

def rowthr(row, n, Mlo, Mhi, log):
    """own certified threshold: least M (found by float bisection) at which the row passes exactly at M0 = M"""
    def fpass(M): return len(fl.search_row(row, n, float(M), 1, True)) > 0
    if row != 'X6C':
        h = rows.RS[row]['hall']
        Mh = least(lambda M: rows.hall(h, n, M), Mlo, Mhi)
        if Mh > Mhi: log.append('%s:hall-open' % row); return Mhi + 1
        lo0 = Mh
    else:
        lo0 = Mlo
    r = cert.certify(row, n, lo0, 4, True)
    if r: log.append('%s@%d:%s,%s' % (row, lo0, r[0], r[1])); return lo0
    if not fpass(Mhi):
        log.append('%s:open' % row); return Mhi + 1
    a, b = lo0, Mhi
    while b - a > 1:
        m = (a + b) // 2
        if fpass(m): b = m
        else: a = m
    for M in list(range(b, min(b + 6, Mhi + 1))) + [Mhi]:
        r = cert.certify(row, n, M, 4, True)
        if r: log.append('%s@%d:%s,%s' % (row, M, r[0], r[1])); return M
    log.append('%s:float-pass-uncertified' % row); return Mhi + 1

def thresholds(b, n, nxv7):
    Mlo, Mhi = band_range(b, n); log = []
    t = {}
    t['X6'] = rowthr('X6C', n, Mlo, Mhi, log)
    t['XV'] = Mlo if n >= nxv7 else Mhi + 1
    rt = {r: rowthr(r, n, Mlo, Mhi, log) for r in ('D1L', 'D2cL', 'D2nL')}
    cf = {k: least(lambda M, k=k: CF[k](n, M), Mlo, Mhi) for k in CF}
    t['D1'] = max(cf['S1'], rt['D1L'])
    t['D2c'] = max(cf['Ch'], rt['D2cL'])
    t['D2n'] = max(cf['HSL'], rt['D2nL'])
    pre = max(cf['split'], cf['HSL'], cf['Ch'], cf['K4'], cf['K5'], rt['D2cL'], rt['D2nL'])
    if pre > Mhi:
        t['CNT'] = Mhi + 1; log.append('CNT:pre-open')
    else:
        d3 = rowthr('D3Y', n, max(Mlo, pre), Mhi, log)
        cnt = max(pre, d3)
        if cnt <= Mhi:
            lc = least(lambda M: loc_ok(n, M), cnt, Mhi)
            log.append('LOC@%d' % lc); cnt = max(cnt, lc)
        t['CNT'] = cnt
    return Mlo, Mhi, t, log

KEYS = ['X6', 'XV', 'D1', 'D2c', 'D2n', 'CNT']
if __name__ == '__main__':
    b = sys.argv[1]; n1, n2 = int(sys.argv[2]), int(sys.argv[3]); outf = sys.argv[4]
    nxv7 = int(sys.argv[5])
    done = set()
    if os.path.exists(outf):
        for line in open(outf):
            if not line.startswith('#'): done.add(int(line.split('\t')[0]))
    with open(outf, 'a') as f:
        for n in range(n1, n2 + 1):
            if n in done: continue
            t0 = time.time()
            Mlo, Mhi, t, log = thresholds(b, n, nxv7)
            f.write('%d\t%d\t%d\t%s\t%s\t%.1f\n' % (n, Mlo, Mhi, ' '.join(str(t[k]) for k in KEYS), ';'.join(log),
                                                   time.time() - t0))
            f.flush()
