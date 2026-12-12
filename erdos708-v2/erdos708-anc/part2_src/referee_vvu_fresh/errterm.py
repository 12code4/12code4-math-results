# Fresh referee (2026-12-05): the integer error term of Lemma VVu-count,
#   |U_V cap I| >= U(V) M - E(V),  E(V) = 15 - sum_{S nonempty} 1/lcm(S),
# for every 4-set V and every window I of M consecutive positive integers.
# (1) exact worst deficit over ALL windows: sup_I (U M - |U_V cap I|) = max G - min G over one period,
#     G(x) = U x - #{1 <= y <= x : some v | y}  (numpy, exact integers scaled by the period);
#     every primitive 4-antichain with max <= NMAX and lcm <= LMAX.
# (2) random 4-antichains with elements up to 1500 and random windows, counted directly element by element.
# usage: errterm.py NMAX LMAX NRAND seed out
import sys, time, random
import numpy as np
from math import gcd
from itertools import combinations
from fractions import Fraction as F

def lcm(a, b): return a // gcd(a, b) * b
def lcms(V):
    out = []
    for r in range(1, 5):
        for S in combinations(V, r):
            l = 1
            for x in S: l = lcm(l, x)
            out.append((r, l))
    return out

def worst_deficit(V):
    P = 1
    for v in V: P = lcm(P, v)
    mark = np.zeros(P + 1, dtype=np.int64)
    for v in V: mark[v::v] = 1
    C = np.cumsum(mark)                                    # C[x] = count in [1, x], x = 0..P
    Un = int(C[P])                                         # U = Un / P
    x = np.arange(P + 1, dtype=np.int64)
    G = Un * x - P * C                                      # P * G(x)
    return F(int(G.max() - G.min()), P), F(Un, P), P

def main(NMAX, LMAX, NR, seed, outp):
    out = open(outp, 'w'); t0 = time.time(); n1 = 0; skip = 0; bad = []; top = None
    for d in range(4, NMAX + 1):
        for a, b, c in combinations(range(2, d), 3):
            V = (a, b, c, d)
            if any(y % x == 0 for x, y in combinations(V, 2)): continue
            if gcd(gcd(a, b), gcd(c, d)) != 1: continue
            P = lcm(lcm(a, b), lcm(c, d))
            if P > LMAX: skip += 1; continue
            wd, U, _ = worst_deficit(V)
            ls = lcms(V)
            E = 15 - sum(F(1, l) for r, l in ls)
            Ui = sum((1 if r % 2 else -1) * F(1, l) for r, l in ls)
            assert Ui == U
            n1 += 1
            if wd > E: bad.append((V, wd, E))
            if top is None or wd > top[0]: top = (wd, V, E)
    print('# (1) exact worst deficit over all windows, primitive 4-antichains max <= %d, lcm <= %d: %d sets (%d skipped for lcm), '
          'violations of deficit <= E(V): %d %s; largest deficit %s = %.4f at %s (E = %.4f); %.0f s'
          % (NMAX, LMAX, n1, skip, len(bad), bad[:3], top[0], float(top[0]), top[1], float(top[2]), time.time() - t0), file=out, flush=True)
    rnd = random.Random(seed); bad2 = []; t1 = time.time(); mind = None
    for it in range(NR):
        while True:
            V = tuple(sorted(rnd.sample(range(2, 1500), 4)))
            if not any(y % x == 0 for x, y in combinations(V, 2)): break
        M = rnd.randint(1, 6000); x0 = rnd.randint(0, 10 ** 6)
        cnt = sum(1 for y in range(x0 + 1, x0 + M + 1) if any(y % v == 0 for v in V))
        ls = lcms(V)
        U = sum((1 if r % 2 else -1) * F(1, l) for r, l in ls); E = 15 - sum(F(1, l) for r, l in ls)
        if cnt < U * M - E: bad2.append((V, M, x0))
        slack = cnt - (U * M - E)
        if mind is None or slack < mind[0]: mind = (slack, V, M, x0)
    print('# (2) random 4-antichains (elements < 1500), random windows (M <= 6000), direct count: %d tests, violations %d %s; '
          'least slack %.4f at %s; %.0f s' % (NR, len(bad2), bad2[:3], float(mind[0]), mind[1:], time.time() - t1), file=out)
    out.close()

if __name__ == '__main__':
    main(int(sys.argv[1]), int(sys.argv[2]), int(sys.argv[3]), int(sys.argv[4]), sys.argv[5])
