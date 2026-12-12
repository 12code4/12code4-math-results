# below23: run band070 checker A (d3l_A.py, imported read-only, unchanged) for one row at one c.
# The q = 1 rows D1L / D2cL carry a code guard c >= 1/2 (ROWS[...]['cmin']); the S30 note (section 3.1, "needs" column
# and section 3.2 step 5) states no c-condition for q = 1 (c_q = 0, so the tau-branch derivative is < 0 for every c;
# Z >= 3 tau holds for D2cL always and for D1L when M <= 16n^2/9).  With RELAX=1 this wrapper lowers that guard to 0
# for D1L / D2cL ONLY; D2nL (8/15) and D3L (16/25) guards are never relaxed, they are proof conditions.
# usage: ROW=D1L RELAX=1 rowA.py sweep c lo hi | fail c n
import os, sys
sys.dont_write_bytecode = True
sys.path.insert(0, '/path/to/erdos-708/src/hall_dec3/band070')
from fractions import Fraction as F
import d3l_A as A
if os.environ.get('RELAX') == '1':
    for nm in ('D1L', 'D2cL'):
        A.ROWS[nm]['cmin'] = F(0)
    A.setrow(A.RN)
mode = sys.argv[1]; c = F(sys.argv[2])
if c < A.R['cmin']:
    print('%s c=%s: hypothesis fails (row needs c >= %s)' % (A.RN, c, A.R['cmin'])); sys.exit(0)
if mode == 'sweep':
    lo, hi = int(sys.argv[3]), int(sys.argv[4])
    lf, nb, used, dt = A.sweep(c, lo, hi)
    print(A.RN + ' checker A  c=%s  n in [%d, %d]: last failing n = %s (row holds on [%s, %d]); blocks %d; %.0f s'
          % (c, lo, hi, lf, (lf + 1) if lf else lo, hi, nb, dt), flush=True)
    print('  grid points used: ' + ', '.join('(%s, %s): %d' % (a, b, k) for (a, b), k in sorted(used.items())))
elif mode == 'fail':
    n = int(sys.argv[3]); bad = A.certify_fail(c, n)
    print(A.RN + ' checker A  c=%s  n=%d: not certified failing: %s' % (c, n, bad if bad else 'none -> FAIL at every grid point'))
