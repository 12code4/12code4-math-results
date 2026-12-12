"""Exact check of Lemma 4.5' (three values, constant 7/3) case by case.
For integer triples x < y < z < 2x with z <= ZMAX, T/n = Y*S(x,y,z) (S = 1/x+1/y+1/z - sum 1/lcm > 0),
and the triple is medium for Y in [z, 2x); case (1) needs Y < 5x/4, case (2) Y >= 5x/4.
Prints the infimum of T/n per case (1), (2a..), (3), (4), (5); case (2) split by the pairs with j = 3.
Usage: python3 triple_cases.py ZMAX"""
import sys
from fractions import Fraction as F
from math import gcd
def lcm(a, b): return a * b // gcd(a, b)
def j(s, t): return s // gcd(s, t)          # lcm = j*t
Z = int(sys.argv[1]); best = {}
def upd(k, v, w):
    if k not in best or v < best[k][0]: best[k] = (v, w)
for x in range(2, Z + 1):
    for y in range(x + 1, min(2 * x, Z + 1)):
        for z in range(y + 1, min(2 * x, Z + 1)):
            S = F(1, x) + F(1, y) + F(1, z) - F(1, lcm(x, y)) - F(1, lcm(x, z)) - F(1, lcm(y, z))
            jx, jxz, jyz = j(x, y), j(x, z), j(y, z)
            exc = [jx == 2, jyz == 2, jxz == 2]
            if exc[0]: upd('(3) (x,y) exceptional', z * S, (x, y, z))
            elif exc[1]: upd('(4) (y,z) exceptional', z * S, (x, y, z))
            elif exc[2]: upd('(5) (x,z) exceptional', z * S, (x, y, z))
            else:
                if 4 * z < 5 * x: upd('(1) x > 4Y/5', z * S, (x, y, z))
                Y = max(F(z), F(5 * x, 4))
                if Y < 2 * x:
                    tag = '(2) j=3 pairs: ' + ','.join(n for n, jj in (('xy', jx), ('xz', jxz), ('yz', jyz)) if jj == 3)
                    upd(tag, Y * S, (x, y, z))
for k in sorted(best): print(k, best[k][0], float(best[k][0]), best[k][1])
print('overall', min(v[0] for v in best.values()))
