# independent brute force: min of F(W) = max(W) * density of multiples of some w in W, over 5-antichains with max <= N
import sys, math, itertools
from fractions import Fraction as F
N = int(sys.argv[1])
def lcm(a, b): return a * b // math.gcd(a, b)
best = None; cnt = 0
for top in range(6, N + 1):
    cand = [a for a in range(2, top) if top % a != 0]
    for S in itertools.combinations(cand, 4):
        if any(S[j] % S[i] == 0 for i in range(4) for j in range(i + 1, 4)): continue
        W = S + (top,); cnt += 1
        tot = 0.0
        for r in range(1, 6):
            for Q in itertools.combinations(W, r):
                l = 1
                for x in Q: l = lcm(l, x)
                tot += (-1) ** (r + 1) / l
        val = top * tot
        if best is None or val < best[0] - 1e-12: best = (val, W)
W = best[1]; tot = F(0)
for r in range(1, 6):
    for Q in itertools.combinations(W, r):
        l = 1
        for x in Q: l = lcm(l, x)
        tot += F((-1) ** (r + 1), l)
print('N', N, 'antichains', cnt, 'min F', W, W[-1] * tot, float(W[-1] * tot), '>= 109/25:', W[-1] * tot >= F(109, 25))
