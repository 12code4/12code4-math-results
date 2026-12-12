"""Referee: inf over medium triples of T/n (Lemma 4.5). T/n = Y*S(x,y,z), S = sum 1/x - sum 1/lcm,
Y in [z, 2x); minimised at Y = z when S > 0. Exhaustive over z <= ZMAX. Also pairs: min lcm/(Y) etc."""
import sys
from math import gcd
from fractions import Fraction as F
ZMAX = int(sys.argv[1]) if len(sys.argv) > 1 else 200
lcm = lambda a, b: a*b//gcd(a, b)
best = (10.0, None); negS = 0
for z in range(3, ZMAX+1):
    for x in range(z//2+1, z-1):
        if 2*x <= z: continue
        for y in range(x+1, z):
            S = 1/x+1/y+1/z-1/lcm(x,y)-1/lcm(x,z)-1/lcm(y,z)
            if S <= 0: negS += 1
            v = z*S
            if v < best[0]: best = (v, (x,y,z))
x,y,z = best[1]
S = F(1,x)+F(1,y)+F(1,z)-F(1,lcm(x,y))-F(1,lcm(x,z))-F(1,lcm(y,z))
print("ZMAX", ZMAX, "min z*S =", z*S, float(z*S), "at", best[1], "S<=0 count", negS)
