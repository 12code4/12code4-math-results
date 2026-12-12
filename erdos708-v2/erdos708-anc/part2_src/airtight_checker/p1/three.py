from fractions import Fraction as F
from math import gcd
def lcm(a,b): return a*b//gcd(a,b)
best=None;cnt=0
Z=500
for z in range(3,Z+1):
    for y in range(z//2+1,z):
        for x in range(z//2+1,y):   # need z<2x
            if 2*x<=z: continue
            Fv=F(1,x)+F(1,y)+F(1,z)-F(1,lcm(x,y))-F(1,lcm(x,z))-F(1,lcm(y,z))
            val=z*Fv
            if best is None or val<best[0]: best=(val,x,y,z)
print('min T/n over triples z<=%d (Y=z):'%Z,best, float(best[0]))
