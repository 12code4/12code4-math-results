# below23: per-n scan of LOC_D* (locD.py) on [lo, hi]: last n with Dstar > D (default D = 3) and the largest D_A bound
# seen for n above it.  Exact integers, every n.
# usage: locD_scan.py c lo hi [D]
import sys, time
sys.dont_write_bytecode = True
sys.path.insert(0, '/path/to/erdos-708/src/hall_dec3/below23')
from fractions import Fraction as F
from locD import locD
c = F(sys.argv[1]); lo, hi = int(sys.argv[2]), int(sys.argv[3]); D = int(sys.argv[4]) if len(sys.argv) > 4 else 3
t0 = time.time(); last = None; maxDA = {}
for n in range(lo, hi + 1):
    ds, DA, _ = locD(c, n)
    if ds > D: last = n
    maxDA[n] = DA
top = max((maxDA[n] for n in maxDA if last is None or n > last), default=None)
print('LOC_%d c=%s n in [%d, %d]: last n with Dstar > %d: %s; max D_A bound above it: %s; %.0f s'
      % (D, c, lo, hi, D, last, top, time.time() - t0), flush=True)
