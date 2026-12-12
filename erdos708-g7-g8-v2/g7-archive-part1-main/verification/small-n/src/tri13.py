"""n = 3, nu = 1 case: for every triple x < y < z = M in (M/2, M], is G = xyz/lcm(x,y,z)
W'-packable at (1,3) relative to M?  (gx_sets.packable transcribes the definition.)
usage: python3 -I tri13.py GX_DIR MMAX"""
import sys
from math import gcd
sys.path.insert(0, sys.argv[1]); import gx_sets
def lcm(a, b): return a // gcd(a, b) * b
N = int(sys.argv[2]); fails = []; cnt = 0
for M in range(3, N + 1):
    lo = M // 2 + 1
    for x in range(lo, M):
        for y in range(x + 1, M):
            G = x * y * M // lcm(lcm(x, y), M); cnt += 1
            if G > 1 and not gx_sets.packable(G, M, u=1, k=3): fails.append((M, x, y, G))
print("triples", cnt, "M 3..%d failures" % N, len(fails), fails[:20])
