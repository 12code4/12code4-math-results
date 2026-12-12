# d4l: below23/locscan.py with a larger cap on the n-block width (default 1024 instead of 64).  The certificate is
# cntlow/cnt.py loc_block(c, n1, n2) (imported read-only, unchanged), which checks S27's Prop LOC for EVERY n in
# [n1, n2] and every M >= c n1^2 (need = max(k - n2 - 1, 1) is the minimum over the block; dbound is monotone in M,
# S27 s. 5), so any partition of [lo, hi] into blocks is valid; wider blocks only lose slack.
# usage: locwide.py c lo hi [bmax]  -> last n in [lo, hi] where LOC fails at block width 1 (None if it holds)
import sys, time
sys.dont_write_bytecode = True
sys.path.insert(0, '/path/to/erdos-708/src/hall_dec3/cntlow')
from fractions import Fraction as F
import cnt
c = F(sys.argv[1]); lo, hi = int(sys.argv[2]), int(sys.argv[3]); BMAX = int(sys.argv[4]) if len(sys.argv) > 4 else 1024
t0 = time.time(); n = lo; b = 1; last = None; nblk = 0; minsl = None
while n <= hi:
    n2 = min(hi, n + b - 1); ok, w = cnt.loc_block(c, n, n2); nblk += 1
    if ok:
        if w is not None and (minsl is None or w[0] < minsl[0]): minsl = (w[0], n, n2, w[1])
        n = n2 + 1; b = min(2 * b, BMAX)
    elif b == 1: last = n; n += 1
    else: b = max(1, b // 4)
    if nblk % 20 == 0: print('  ... n=%d blocks=%d %.0fs' % (n, nblk, time.time() - t0), flush=True)
print('LOC c=%s n in [%d, %d]: last failing n = %s; blocks %d (cap %d); least slack (slack, n1, n2, k) = %s; %.0f s'
      % (c, lo, hi, last, nblk, BMAX, minsl, time.time() - t0), flush=True)
