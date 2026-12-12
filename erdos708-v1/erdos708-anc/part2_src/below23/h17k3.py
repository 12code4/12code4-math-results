# below23: S22's D3 row (thm14/h17.py, imported read-only, unchanged) with k_max = n + 3 (Thm 13 Prop L2 / LOC_3 setting).
# The new CONF entry is D3 with ex = 3; h17's row() uses GRIDS[name], so the D3 grid is registered under the new name.
# usage: h17k3.py c [c ...]
import sys
sys.dont_write_bytecode = True
sys.path.insert(0, '/path/to/erdos-708/src/hall_dec3/thm14')
from fractions import Fraction as F
import h17
h17.CONF['D3k3'] = dict(h17.CONF['D3'], ex=3); h17.GRIDS['D3k3'] = h17.GRIDS['D3']
for cs in sys.argv[1:]:
    n0, Ts, ls, fails, spot = h17.row('D3k3', F(cs))
    print('D3k3 c=%s n0=%d T*=%s lam*=%s | n0-1 fails on grid: %s | spot: %s' % (cs, n0, Ts, ls, fails, spot), flush=True)
