# Every-n run of checker B (band070/d3l_B.py, mpmath intervals) for rows D1L / D2cL at one c.
# For each n: try the last certified grid point; if it fails, take candidates from checker A's float
# prefilter (d3l_A.fl_cands, not a certificate) and certify one with checker B. Any n with no certified
# point is reported. usage: ROW=D1L every_n.py c n_lo n_hi   (prints one summary line + per-point switches)
import sys, os, time
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'band070'))
from fractions import Fraction as F
import d3l_B, d3l_A
d3l_A.setrow(d3l_B.RN)
c = F(sys.argv[1]); lo, hi = int(sys.argv[2]), int(sys.argv[3]); t0 = time.time()
cur = None; bad = []; switches = []; npass = 0
for n in range(lo, hi + 1):
    if cur is not None and d3l_B.check(c, n, *cur):
        npass += 1; continue
    got = None
    for x in d3l_A.fl_cands(c, n):
        if d3l_B.check(c, n, *x): got = x; break
    if got is None:
        bad.append(n); continue
    cur = got; npass += 1; switches.append((n, str(got[0]), str(got[1])))
print('%s checker B every n  c=%s  n in [%d, %d]: certified PASS %d of %d; not certified: %s; %.0f s'
      % (d3l_B.RN, c, lo, hi, npass, hi - lo + 1, bad or 'none', time.time() - t0))
for s in switches: print('  point from n=%d: (T, lam)=(%s, %s)' % s)
