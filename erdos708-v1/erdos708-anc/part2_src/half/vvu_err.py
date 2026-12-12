# half, VVu builder 2026-12-05: the integer error term of the union count (notes/vvu-claude-2026-12-05.md, section 4).
# Claim [proved]: for a 4-antichain V and any window I of M consecutive integers,
#     |U_V cap I| >= U(V) M - E(V),   E(V) = 15 - sum_{S nonempty} 1/lcm(S)  (< 15).
# Check [verified, exact integers]: for every primitive 4-antichain V with max <= NMAX and lcm(V) <= LMAX, the exact
# worst deficit over ALL windows, sup_I (U M - |U_V cap I|) = max G - min G with G(x) = U x - #(U_V cap [1, x]) over one
# period x in [0, lcm), is computed and compared with E(V); also every gV (g = 2, 3) for the first few sets
# (scale check), and random windows (a, M) checked directly by counting.  Reports violations (must be 0) and the largest
# exact deficit seen.
# usage: vvu_err.py NMAX LMAX
import sys, time, random
import numpy as np
from math import gcd
from fractions import Fraction as F
from itertools import combinations
from functools import reduce

def lcm(a, b): return a // gcd(a, b) * b
def Ufrac(V):
    U = F(0)
    for r in range(1, len(V) + 1):
        for S in combinations(V, r): U += F((-1) ** (r + 1), reduce(lcm, S))
    return U
def Eproved(V):
    return 15 - sum(F(1, reduce(lcm, S)) for r in range(1, 5) for S in combinations(V, r))
def sup_deficit(V):
    """exact sup over windows of U M - count: max - min of G(x) = U x - N(x), x = 0..L (G(L) = G(0) = 0)."""
    L = reduce(lcm, V); U = Ufrac(V); Un, Ud = U.numerator, U.denominator
    assert Ud <= L and abs(Un) <= L * L              # int64-safe: |Un x - Ud N| <= 2 L^2 < 2^62 for L < 2^30
    mark = np.zeros(L + 1, dtype=np.int64)
    for v in V: mark[v::v] = 1
    Nx = np.cumsum(mark); x = np.arange(L + 1, dtype=np.int64)
    g = Un * x - Ud * Nx                       # Ud * G(x), integers; g[0] = 0
    gmax, gmin = int(g.max()), int(g.min())
    return F(gmax - gmin, Ud)

if __name__ == '__main__':
    NMAX, LMAX = int(sys.argv[1]), int(sys.argv[2]); t0 = time.time()
    rnd = random.Random(1); n = 0; bad = 0; worst = (F(0), None); skipped = 0; wtests = 0
    for d in range(5, NMAX + 1):
        for a, b, c in combinations(range(2, d), 3):
            V = (a, b, c, d)
            if any(V[j] % V[i] == 0 for i in range(4) for j in range(i + 1, 4)): continue
            if reduce(gcd, V) != 1: continue
            if reduce(lcm, V) > LMAX: skipped += 1; continue
            n += 1; sd = sup_deficit(V); E = Eproved(V)
            if sd > E:
                bad += 1; print('  VIOLATION V=%s sup deficit %s > E %s' % (V, sd, E))
            if sd > worst[0]: worst = (sd, V)
            # direct windows
            U = Ufrac(V)
            for _ in range(3):
                a0 = rnd.randint(1, 10 ** 6); M = rnd.randint(1, 3 * reduce(lcm, V))
                cnt = sum(1 for x in range(a0, a0 + M) if any(x % v == 0 for v in V)) if M <= 20000 else None
                if cnt is None: continue
                wtests += 1
                if cnt < U * M - E: bad += 1; print('  WINDOW VIOLATION V=%s a=%d M=%d' % (V, a0, M))
    # scaled copies of a few sets with the largest deficits
    for g in (2, 3):
        V = tuple(g * v for v in worst[1]); sd = sup_deficit(V)
        if sd > Eproved(V): bad += 1; print('  VIOLATION (scaled) V=%s' % (V,))
        print('  scaled %s: sup deficit %s = %.4f (E = %.4f)' % (V, sd, float(sd), float(Eproved(V))))
    print('ERR: %d primitive 4-antichains with max <= %d and lcm <= %d (%d skipped for lcm), %d random windows: '
          '%d violations; largest exact sup deficit %s = %.4f at %s (proved bound E < 15); %.0f s'
          % (n, NMAX, LMAX, skipped, wtests, bad, worst[0], float(worst[0]), worst[1], time.time() - t0), flush=True)
