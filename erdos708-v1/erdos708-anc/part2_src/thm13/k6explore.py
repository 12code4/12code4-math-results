# hall16 diagnostic: min of F(W) = max(W) * density(U_W) over K-antichains with max(W) <= B (brute force, exact).
import sys, math, itertools
from fractions import Fraction as F
K = int(sys.argv[1]); B = int(sys.argv[2])
def dens(W):
    s = F(0)
    for r in range(1, len(W) + 1):
        for S in itertools.combinations(W, r):
            l = 1
            for x in S: l = l * x // math.gcd(l, x)
            s += F((-1) ** (r + 1), l)
    return s
best = None
for mx in range(K + 1, B + 1):
    for rest in itertools.combinations(range(2, mx), K - 1):
        W = rest + (mx,)
        if any(W[j] % W[i] == 0 for i in range(K) for j in range(i + 1, K)): continue
        f = mx * dens(W)
        if best is None or f < best[0]: best = (f, W)
print('K', K, 'B', B, 'min F', best[0], float(best[0]), 'at', best[1])
