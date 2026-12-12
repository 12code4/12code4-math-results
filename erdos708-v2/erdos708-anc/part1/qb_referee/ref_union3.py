"""Referee: exact min over ALL windows (one full period) of |C_x u C_y u C_z| for medium triples
Y/2 < x < y < z <= Y, Y = M/n; reports min(union) - 2n and min over pairs of union2 - (2n - ceil(2n/3)).
Usage: python3 ref_union3.py nlo nhi Mspec   (Mspec: 'sq' -> M = n^2 ; 'sq+k' -> n^2+k)"""
import sys, numpy as np
from math import gcd
lcm = lambda a, b: a*b//gcd(a, b)
nlo, nhi, spec = int(sys.argv[1]), int(sys.argv[2]), sys.argv[3]
for n in range(nlo, nhi+1):
    M = n*n + (int(spec[3:]) if spec.startswith('sq+') else 0)
    vals = [v for v in range(1, M+1) if 2*v*n > M and v*n <= M]
    best3 = None; best2 = None
    def cnt(m, X): return (X+M)//m - X//m
    for i, x in enumerate(vals):
        for j in range(i+1, len(vals)):
            y = vals[j]; L2 = lcm(x, y); X = np.arange(L2, dtype=np.int64)
            u2 = cnt(x, X) + cnt(y, X) - cnt(L2, X); m2 = int(u2.min())
            if best2 is None or m2 < best2[0]: best2 = (m2, x, y)
            for z in vals[j+1:]:
                L = lcm(L2, z); X = np.arange(L, dtype=np.int64)
                u = (cnt(x, X)+cnt(y, X)+cnt(z, X)-cnt(L2, X)-cnt(lcm(x, z), X)-cnt(lcm(y, z), X)+cnt(L, X))
                m = int(u.min())
                if best3 is None or m < best3[0]: best3 = (m, x, y, z)
    c23 = -(-2*n//3)
    print('n=%d M=%d: min union3 - 2n = %s %s ; min union2 - (2n - ceil(2n/3)) = %s %s' % (
        n, M, None if best3 is None else best3[0]-2*n, best3[1:] if best3 else '', best2[0]-(2*n-c23), best2[1:]))
