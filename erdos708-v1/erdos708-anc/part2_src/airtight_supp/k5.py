from fractions import Fraction as Fr
from math import gcd
from itertools import combinations
import sys
def lcm(a,b): return a*b//gcd(a,b)
def E(W):
    s=Fr(0)
    for r in range(1,len(W)+1):
        for S in combinations(W,r):
            l=1
            for x in S: l=lcm(l,x)
            s+=Fr((-1)**(r+1),l)
    return s
def F(W): return max(W)*E(W)
print('witness', F((18,24,27,28,30)), Fr(275,63), float(Fr(275,63)), float(Fr(109,25)))
B=int(sys.argv[1])
best=None
def rec(cur, start):
    global best
    if len(cur)==5:
        f=F(cur)
        if best is None or f<best[0]: best=(f,tuple(cur))
        return
    for x in range(start, B+1):
        if all(x%y for y in cur): rec(cur+[x], x+1)
rec([],2)
print(B, best, float(best[0]))
