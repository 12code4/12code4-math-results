import sys
from math import isqrt
def isprime(n):
    if n<2: return False
    i=2
    while i*i<=n:
        if n%i==0: return False
        i+=1
    return True
def packable(d,M,r,k=2):
    # k=2 only
    for a in range(1,isqrt(d)+1):
        if d%a: continue
        b=d//a
        comps=sorted([x for x in (a,b) if x>1 and not isprime(x)],reverse=True)
        if all(M//q>=r+1+i for i,q in enumerate(comps)): return True
    return False
def GS(M,r): return [d for d in range(2,M+1) if not packable(d,M,r)]
print(538,GS(538,10))
bad=[M for M in range(539,1320) if GS(M,10)]
print("M in [539,1319] with nonempty GS:",bad)
