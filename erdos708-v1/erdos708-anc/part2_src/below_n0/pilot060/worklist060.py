# Work lists for the bands 0.65 n^2 <= M < (2/3) n^2 (band 065) and 0.6 n^2 <= M < 0.65 n^2 (band 060) below their
# certified band starts (S36: D3Lv 380 at c = 0.65, 447 at c = 0.6).  Reuses pilot067/worklist067.py and through it
# pilot070/worklist070.py by import (both read-only, unchanged): worklist067's import installs row D3Lv (S33) and the
# checker-B case1 dispatch (cmin = 16/31 only for D3Lv); worklist070.work(n) is used verbatim.  Only the band constants
# and the CNT test are set here, in this process:
#   band 065 : exact 20M >= 13n^2 and 3M < 2n^2,  n in [15, 379];  band 060 : 5M >= 3n^2 and 20M < 13n^2, n in [15, 446].
#   X6/XV6/D1/D2c/D2n5 : map19 at c = CLO (S23 forms, valid at every c; per (n, M) independent of c).
#   XV  : n >= NXV7 -> XV7 closes every M >= CLO n^2 (S36 rows/xv7_sweep.txt: checker A every n in [NXV7, 2200];
#         checker B new6b.py every n of the band used here, scratch xv7B.txt).  NXV7 = 129 (0.65), 154 (0.6).
#   D1 / D2c / D2n : S1 & D1L, Ch & D2cL, HSL & D2nL at M0 = M (checker A; cmin 1/2, 1/2, 8/15 asserted by A).
#   CNT (|V| >= 3, any k): S30 split, as S32 Regimes I-III / S36 s.1.1 (valid for c in (1/2, 2/3)):
#         k >= n+2: Prop LOC, monotone in M; scanned with S27's certificate on [20, 4000] at c = CLO (S36 rows/cnt_loc.txt:
#               last failure 101 at 0.65, 104 at 0.6), locwide above, S27 tail -> used for n >= NLOC = 102 / 105 only.
#         k <= n+1: 2M >= n(n+3) (Lemma D3 -> D <= 1), then m' = 1, 2: D2cL, D2nL; m' = 3: HSL & D3Lv (cmin 16/31);
#               m' = 4: K4 (71M >= 20(2n-1)(n+15)) -- D4L is unusable in both bands since its Hall condition HS4L
#               (M^3 >= 8n(2n-1)^4) fails at every listed (n, M) (asserted per n at Mhi below); m' >= 5: K4 (S36 table)
#               and, redundantly, K5 (21M >= 5(2n-1)(n+31)); Ch.
# Every D_qL closing point below the S23 value is re-certified by checker B at the same (T, lam) (worklist070.work).
# usage: worklist060.py {065|060} out.tsv thr.tsv [nlo nhi]
import os, sys
from fractions import Fraction as F
sys.dont_write_bytecode = True
ROOT = os.environ.get('ERDOS708', '/path/to/erdos-708')
sys.path.insert(0, ROOT + '/src/hall_dec3/below_n0/pilot067')
import worklist067 as W67                    # D3Lv rows + checker-B case1 dispatch; W67.W = worklist070
W = W67.W
assert 'D3Lv' in W.A.ROWS and 'D3Lv' in W.B.ROWS

#            CLO          CHI          NXV7 NLOC  nlo  nhi
BANDS = {'065': (F(13, 20), F(2, 3), 129, 102, 15, 379),
         '060': (F(3, 5), F(13, 20), 154, 105, 15, 446)}
def K5(n, M): return 21 * M >= 5 * (2 * n - 1) * (n + 31)
def HS4L(n, M): return M ** 3 >= 8 * n * (2 * n - 1) ** 4
def setband(b):
    clo, chi, nxv7, nloc = BANDS[b][:4]
    W.CLO, W.CHI, W.NXV7 = clo, chi, nxv7
    W.TESTS['CNT'] = (lambda n, M: n >= nloc and W.D3lem(n, M) and W.HSL(n, M) and W.Ch(n, M) and W.K4(n, M)
                      and K5(n, M) and W.row_ok('D2cL', n, M) and W.row_ok('D2nL', n, M) and W.row_ok('D3Lv', n, M),
                      ['D2cL', 'D2nL', 'D3Lv'])

if __name__ == '__main__':
    band, outf, thrf = sys.argv[1], sys.argv[2], sys.argv[3]
    setband(band)
    nlo, nhi = BANDS[band][4:]
    if len(sys.argv) > 5: nlo, nhi = int(sys.argv[4]), int(sys.argv[5])
    W.gsfast.tables(W.ceilF(W.CHI * nhi * nhi) + 10)
    a, b, p, q = W.CLO.numerator, W.CLO.denominator, W.CHI.numerator, W.CHI.denominator
    with open(outf, 'w') as f, open(thrf, 'w') as g:
        g.write('# band %s: %s n^2 <= M < %s n^2, NXV7 %d, LOC from n = %d, CNT with D3Lv, K4, K5.  n Mlo Mhi feasible '
                'listed  thresholds (least closed M, Mhi+1 = open on the whole band) %s  source  B-recheck  sec\n'
                % (band, W.CLO, W.CHI, W.NXV7, BANDS[band][3], ' '.join(W.KEYS)))
        for n in range(nlo, nhi + 1):
            Mlo, Mhi = W.ceilF(W.CLO * n * n), W.ceilF(W.CHI * n * n) - 1
            assert b * Mlo >= a * n * n and b * (Mlo - 1) < a * n * n          # Mlo = least M in the band
            assert q * Mhi < p * n * n and q * (Mhi + 1) >= p * n * n          # Mhi = largest M in the band
            assert not HS4L(n, Mhi)                                            # D4L's Hall condition fails: D4L unusable
            n_, out, info = W.work(n)
            for M, mask in out:
                assert b * M >= a * n * n and q * M < p * n * n and 0 < mask < 64  # exact band membership
                f.write('%d\t%d\t%d\n' % (n, M, mask))
            g.write(info + '\n'); g.flush()
