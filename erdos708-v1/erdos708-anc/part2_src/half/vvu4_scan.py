# half, builder 2026-12-04 evening (task 3, [heuristic] exploration only, no certificate):
# exact-union density of a 4-antichain vs S38's Bonferroni count.  For V = {v1<..<v4} put D = sum 1/v,
# U = sum_{S nonempty} (-1)^{|S|+1} / lcm(S) (density of the multiples of V), t = sum v4/v (spread, as Lemma VVs).
# Bonferroni (Lemma VVs, (a')) uses U >= D - N = (1 - R/2) D >= (1 - rho4(s)/2) D for t <= s.  The exact union can only
# be larger.  For each grid s = 4 + j/20 up to SMAX this prints min U/D over all primitive 4-antichains with max <= NMAX
# and t <= s (brute force; NOT a bound for larger max), next to 1 - rho4(s)/2 from a VVs table, and the minimiser.
# usage: vvu4_scan.py NMAX SMAX table
import sys
from fractions import Fraction as F
from math import gcd
from itertools import combinations
NMAX, SMAX, TAB = int(sys.argv[1]), F(sys.argv[2]), sys.argv[3]
rho = {}
for line in open(TAB):
    if not line.startswith('#'):
        a, b = line.split()[:2]; rho[F(a)] = F(b)
def lcm(a, b): return a // gcd(a, b) * b
G = [F(4) + F(j, 20) for j in range(1, int((SMAX - 4) * 20) + 1)]
best = {g: (F(2), None) for g in G}
for d in range(4, NMAX + 1):
    for a, b, c in combinations(range(max(2, d // 7), d), 3):
        if d % a == 0 or d % b == 0 or d % c == 0 or b % a == 0 or c % a == 0 or c % b == 0: continue
        if d / a + d / b + d / c + 1 > float(SMAX) + 1e-9: continue
        if gcd(gcd(a, b), gcd(c, d)) != 1: continue
        t = F(d, a) + F(d, b) + F(d, c) + 1
        if t > SMAX: continue
        V = (a, b, c, d); D = sum(F(1, v) for v in V); U = F(0)
        for r in range(1, 5):
            for S in combinations(V, r):
                L = 1
                for v in S: L = lcm(L, v)
                U += F((-1) ** (r + 1), L)
        u = U / D
        for g in G:
            if g >= t and u < best[g][0]: best[g] = (u, V)
print('# s  minU/D(max<=%d)  1-rho4/2  gain  minimiser' % NMAX)
for g in G:
    u, V = best[g]; bo = 1 - rho.get(g, F(6, 7)) / 2
    print('%-6s %.5f  %.5f  %+.5f  %s' % (g, float(u), float(bo), float(u - bo), V), flush=True)
