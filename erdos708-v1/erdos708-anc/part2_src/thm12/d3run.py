# hall15: Prop D3 thresholds at c < 2/3 using the lab's new11.py (imported read-only; conditions (J7), (Q3) unchanged).
import sys
sys.dont_write_bytecode = True
sys.path.insert(0, '../thm11')
import new11
from fractions import Fraction as F
for cs in sys.argv[1:]:
    c = F(cs)
    grid = list(new11.grid(F(3), F(6), F(1, 100)))
    best = None
    for T in grid:
        r = new11.nR(c, T)
        if r is not None and (best is None or r < best[0]): best = (r, T)
    n0, Ts = best
    fails = all(not new11.ok(n0 - 1, c, T) for T in grid)
    spot = all(new11.ok(x, c, Ts) for x in (n0 + 1, n0 + 7, 2 * n0, 10 * n0, 1000 * n0))
    print('D3 c', c, 'n0', n0, 'T*', Ts, '| n0-1 fails on whole grid:', fails, '| spot:', spot, flush=True)
