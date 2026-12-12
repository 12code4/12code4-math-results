# hall13: n0 table for D1/D1b/D2c/D2n on the grid T = i/100, i = 200..400 (60-digit Decimal), n0 - 1 fails on the
# whole grid; second checker ref10.cert (exact rationals, directed rounding) at (n0, T*) and at (n0 - 1, every T).
import sys
from fractions import Fraction as F
import new10, ref10
cs = [F(x) for x in sys.argv[1].split(',')]
confs = sys.argv[2].split(',') if len(sys.argv) > 2 else ['D1', 'D1b', 'D2c', 'D2n']
grid = [F(i, 100) for i in range(200, 401)]
for c in cs:
    for X in confs:
        best = None
        for T in grid:
            r = new10.nR(c, X, T)
            if r is not None and (best is None or r < best[0]): best = (r, T)
        n0, Ts = best
        fails = all(not new10.ok(n0 - 1, c, X, T) for T in grid)
        spot = all(new10.ok(m, c, X, Ts) for m in (n0 + 1, n0 + 7, 2 * n0, 10 * n0, 1000 * n0))
        r_pass = ref10.cert(c, X, n0, Ts)
        r_fail = [ref10.cert(c, X, n0 - 1, T) for T in grid]
        print(f"c={c} {X}: n0={n0} T*={Ts} | n0-1 fails on grid (Decimal): {fails} | spot n0+1,+7,2n0,10n0,1000n0: {spot}"
              f" | ref10 pass at n0: {r_pass} | ref10 at n0-1: {sum(1 for x in r_fail if x is False)} certified fails,"
              f" {sum(1 for x in r_fail if x is None)} undecided, {sum(1 for x in r_fail if x is True)} passes", flush=True)
