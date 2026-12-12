"""Stage 2: per-modulus class-3 sufficient condition with Y = r = sqrt(M)
(d^2 > M, u^2 <= M, q = floor(M/d) >= u), demand bound sum m_e <= n.
theta = rho + (1+rho)/sigma, sigma = ceil(sqrt(isqrt(M)+1)), rho = gamma/d ('exact').
Prints least slack (u-1) - theta*(n+u-1-q) per (n, M)."""
import sys
from fractions import Fraction as F
from math import isqrt
from c3cond import spf_table, gamma
def worst(n, M, spf):
    R = isqrt(M)
    sigma = isqrt(R + 1)
    if sigma * sigma < R + 1: sigma += 1
    best = None
    for u in range(2, R + 1):
        for p in range(2, min(u, spf[u]) + 1):
            if spf[p] != p: continue
            d = p * u
            if d * d <= M: continue
            q = M // d
            if q < u: continue
            g = gamma(d, u, p, M, 'exact', spf)
            rho = F(g, d)
            th = rho + (1 + rho) / sigma
            sl = (u - 1) - max(th * (n + u - 1 - q), 0)
            if th >= 1: sl = min(sl, F(-1))
            if best is None or sl < best[0]: best = (sl, d, p, u, q)
    return best
if __name__ == '__main__':
    cs = [F(x) for x in sys.argv[3].split(',')]
    for n in range(int(sys.argv[1]), int(sys.argv[2]) + 1, int(sys.argv[4]) if len(sys.argv) > 4 else 1):
        row = [n]
        for c in cs:
            M = int(c * n * n); spf = spf_table(M + 1)
            w = worst(n, M, spf)
            row.append((str(c), round(float(w[0]), 3), w[1:]))
        print(*row)
