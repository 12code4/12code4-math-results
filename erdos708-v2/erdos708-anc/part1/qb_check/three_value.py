#!/usr/bin/env python3
"""Lemma 4.5 (three values) check, own code, exact Fractions.
T(x,y,z) = M/x + M/y + M/z - M/lcm(x,y) - M/lcm(x,z) - M/lcm(y,z), for Y/2 < x < y < z <= Y, Y = M/n.
Part A: least T/n over all triples, n = 9..40, M in {n^2, n^2+floor(n/2), n^2+ceil(n/2), n^2+n, (n+3)^2, 2n^2, 3n^2, 4n^2}
        (n^2 + n/2 is not an integer for odd n: both roundings are used).
Part B: all M >= n^2 at once.  T/n = Y*S(x,y,z), S = 1/x+1/y+1/z-sum 1/lcm; a triple is in range iff z <= Y < 2x,
        and S > 0 here, so its least value over real Y >= max(n, z) is at Y = max(n,z) (attained: M = n*max(n,z)).
        So inf over all integer M >= n^2 of the least T/n = min over triples x<y<z<2x of max(n,z)*S(x,y,z).
        Computed exactly for all triples with z <= ZMAX.  Triples with z > ZMAX: reported separately (min of z*S over
        ZMAX/2.. range is the tail value; see output)."""
import sys
from fractions import Fraction as F
from math import gcd

def lcm(a, b):
    return a * b // gcd(a, b)

def S(x, y, z):
    return F(1, x) + F(1, y) + F(1, z) - F(1, lcm(x, y)) - F(1, lcm(x, z)) - F(1, lcm(y, z))

def least_ratio(n, M):
    Y = F(M, n)
    xs = [v for v in range(1, int(Y) + 1) if 2 * v > Y]
    best = None
    for i, x in enumerate(xs):
        for j in range(i + 1, len(xs)):
            y = xs[j]
            for z in xs[j + 1:]:
                r = Y * S(x, y, z)
                if best is None or r < best[0]:
                    best = (r, x, y, z)
    return best

mode = sys.argv[1]
if mode == 'A':
    overall = None
    for n in range(9, 41):
        Ms = sorted({n*n, n*n + n//2, n*n + (n+1)//2, n*n + n, (n+3)**2, 2*n*n, 3*n*n, 4*n*n})
        row = []
        for M in Ms:
            b = least_ratio(n, M)
            if b is None:
                row.append(f"M={M}: <3 values"); continue
            row.append(f"M={M}: {float(b[0]):.4f} at {b[1:]}")
            if overall is None or b[0] < overall[0]:
                overall = (b[0], n, M) + b[1:]
        print(f"n={n}: " + "; ".join(row), flush=True)
    print(f"OVERALL least T/n = {overall[0]} = {float(overall[0]):.6f} at n={overall[1]}, M={overall[2]}, (x,y,z)={overall[3:]}")
elif mode == 'B':
    ZMAX = int(sys.argv[2])
    # best[z] = min over x<y<z<2x of z*S(x,y,z)
    bestz = {}
    for z in range(3, ZMAX + 1):
        b = None
        for x in range(z // 2 + 1, z - 1):
            for y in range(x + 1, z):
                r = z * S(x, y, z)
                if b is None or r < b[0]:
                    b = (r, x, y)
        if b is not None:
            bestz[z] = b
    # for each n: min over z of max(n,z)*S = min( n/z * bestz-ratio ... ) need per-triple, but max(n,z)*S = (max(n,z)/z)*(z*S)
    # and for fixed z the factor max(n,z)/z is constant, so min over the triples with that z is (max(n,z)/z)*bestz[z].
    for n in range(9, 41):
        cand = [(F(max(n, z), z) * b[0], z, b[1], b[2]) for z, b in bestz.items()]
        m = min(cand)
        print(f"n={n}: inf over all M>=n^2 (triples with z<={ZMAX}) of least T/n = {m[0]} = {float(m[0]):.6f} at (x,y,z)=({m[2]},{m[3]},{m[1]}), M=n*max(n,z)={n*max(n,m[1])}")
    tail = min((b[0], z) for z, b in bestz.items() if z > ZMAX // 2)
    print(f"min of z*S over z in ({ZMAX//2},{ZMAX}] = {tail[0]} = {float(tail[0]):.6f} at z={tail[1]}")
    glob = min((b[0], z, b[1], b[2]) for z, b in bestz.items())
    print(f"global min of z*S over all z<={ZMAX}: {glob[0]} = {float(glob[0]):.6f} at (x,y,z)=({glob[2]},{glob[3]},{glob[1]})")
