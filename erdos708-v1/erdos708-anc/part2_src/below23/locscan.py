# below23: LOC only (S27 Prop LOC via cntlow/cnt.py loc_block, imported read-only, unchanged), adaptive n-blocks as in
# cnt.scan but without the TRI/cheap columns (TRI is not used below 16/21).  Exact integers.
# usage: locscan.py c lo hi   -> last n in [lo, hi] where LOC fails (None if it holds on all of [lo, hi])
import sys, time
sys.dont_write_bytecode = True
sys.path.insert(0, '/path/to/erdos-708/src/hall_dec3/cntlow')
from fractions import Fraction as F
import cnt
c = F(sys.argv[1]); lo, hi = int(sys.argv[2]), int(sys.argv[3]); t0 = time.time()
n = lo; b = 1; last = None; nblk = 0
while n <= hi:
    n2 = min(hi, n + b - 1); ok, w = cnt.loc_block(c, n, n2); nblk += 1
    if ok: n = n2 + 1; b = min(2 * b, 64)
    elif b == 1: last = n; n += 1
    else: b = max(1, b // 4)
print('LOC c=%s n in [%d, %d]: last failing n = %s; blocks %d; %.0f s' % (c, lo, hi, last, nblk, time.time() - t0), flush=True)
