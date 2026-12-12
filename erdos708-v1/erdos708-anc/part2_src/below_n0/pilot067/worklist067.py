# Work lists with S33's row D3Lv (D3L with the sharp V-V constant c_3 = 20/31 of Lemma VV*) in the m >= 3 (CNT) closure.
# Reuses pilot070/worklist070.py by import (read-only, unchanged); only its band constants and its CNT test are
# overridden in this process:
#   band 067  : (2/3) n^2 <= M < 0.7 n^2  (exact: 3M >= 2n^2 and 10M < 7n^2), n in [15, 355] (band n0 = 356, S33:
#               D3Lv 356, X6 321, XV7 123, D2n 188, D2c 89, D1 64, K4 79, Ch 107, HSL 106, LOC 100 at c = 2/3).
#               XV closed on the whole band for n >= 123 (S29 XV7 at c = 2/3; S30 s.6 "XV7 closes all M >= (2/3)n^2").
#   band 070v : 0.7 n^2 <= M < 0.77 n^2, n in [15, 478]: S31's list recomputed with D3Lv (S31's work070.tsv kept D3L).
# Everything else is worklist070's work(n) verbatim: X6/XV6/D1/D2c/D2n5 from map19 at c = CLO (S23 forms, valid at every
# c), D1L/D2cL/D2nL at M0 = M by checker A, CNT = n >= 100 (LOC) and Lemma D3, HSL, Ch, K4, D2cL, D2nL, D3Lv at M0 = M;
# every closing point below the S23 value re-certified by checker B at the same (T, lam) (for D3Lv: d3l_vv's checker-B
# variant, cmin = 16/31, used ONLY for row D3Lv; the S30 rows keep checker B's original case1).
# usage: worklist067.py {067|070v} out.tsv thr.tsv [nlo nhi nproc]
import os, sys, multiprocessing as mp
from fractions import Fraction as F
sys.dont_write_bytecode = True
ROOT = os.environ.get('ERDOS708', '/path/to/erdos-708')
sys.path.insert(0, ROOT + '/src/hall_dec3/below_n0/pilot070')
import worklist070 as W                      # sets up paths, imports map19, gsfast, gscore, d3l_A (A), d3l_B (B)
A, B = W.A, W.B
_case1_orig = B.Row.case1
sys.path.insert(0, ROOT + '/src/hall_dec3/vvstar')
import d3l_vv                                # adds row 'D3Lv' to A.ROWS / B.ROWS; replaces B.Row.case1 by case1_v
assert A.ROWS['D3Lv']['vvt'] == F(20, 31) and A.ROWS['D3Lv']['cmin'] == F(16, 31)
_case1_vv = B.Row.case1
assert _case1_vv is d3l_vv.case1_v and _case1_orig is not _case1_vv
def _case1(s, T, cert=False):                # D3Lv -> cmin 16/31 variant; S30 rows -> original (as in S31)
    return (_case1_vv if B.RN == 'D3Lv' else _case1_orig)(s, T, cert)
B.Row.case1 = _case1

BANDS = {'067': (F(2, 3), F(7, 10), 123, 15, 355), '070v': (F(7, 10), F(77, 100), 109, 15, 478)}
def setband(b):
    W.CLO, W.CHI, W.NXV7 = BANDS[b][:3]
    W.TESTS['CNT'] = (lambda n, M: n >= 100 and W.D3lem(n, M) and W.HSL(n, M) and W.Ch(n, M) and W.K4(n, M)
                      and W.row_ok('D2cL', n, M) and W.row_ok('D2nL', n, M) and W.row_ok('D3Lv', n, M),
                      ['D2cL', 'D2nL', 'D3Lv'])

if __name__ == '__main__':
    band, outf, thrf = sys.argv[1], sys.argv[2], sys.argv[3]
    setband(band)
    nlo, nhi = BANDS[band][3:]; npr = 1
    if len(sys.argv) > 6: nlo, nhi, npr = int(sys.argv[4]), int(sys.argv[5]), int(sys.argv[6])
    W.gsfast.tables(W.ceilF(W.CHI * nhi * nhi) + 10)
    lo_num, lo_den, hi_num, hi_den = W.CLO.numerator, W.CLO.denominator, W.CHI.numerator, W.CHI.denominator
    ctx = mp.get_context('fork')             # workers inherit the overrides above
    pool = ctx.Pool(npr) if npr > 1 else None
    it = pool.imap(W.work, range(nlo, nhi + 1)) if pool else map(W.work, range(nlo, nhi + 1))
    with open(outf, 'w') as f, open(thrf, 'w') as g:
        g.write('# band %s: %s n^2 <= M < %s n^2, row D3Lv in CNT.  n Mlo Mhi feasible listed  thresholds (least closed M, '
                'Mhi+1 = open on the whole band) %s  source  B-recheck  sec\n' % (band, W.CLO, W.CHI, ' '.join(W.KEYS)))
        for n, out, info in it:
            for M, mask in out:
                assert lo_den * M >= lo_num * n * n and hi_den * M < hi_num * n * n   # exact band membership
                f.write('%d\t%d\t%d\n' % (n, M, mask))
            g.write(info + '\n'); g.flush()
    if pool: pool.close(); pool.join()
