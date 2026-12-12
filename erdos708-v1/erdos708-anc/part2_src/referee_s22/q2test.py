import sys; sys.path.insert(0,'.')
from fractions import Fraction as F
import myD
# evaluate with the b*>=1/2 gate removed (C1 sup<1 only)
def ok(q,ex,c,n,T,lam,mode='up'):
    C1,C2,d = myD.evalrow(q,ex,c,n,T,lam,mode)
    return d['sup']<1 and C2, d
G=[F(i,100) for i in range(150,601)]; L=[F(i,4) for i in range(5)]
def nthr(q,ex,c,T,lam,hi=10**12):
    if not ok(q,ex,c,hi,T,lam)[0]: return None
    lo=999
    while hi-lo>1:
        m=(lo+hi)//2
        if ok(q,ex,c,m,T,lam)[0]: hi=m
        else: lo=m
    return hi
best=None
for T in G[::5]:
    for lam in L:
        r=nthr(2,3,'1/2',T,lam)
        if r and (best is None or r<best[0]): best=(r,T,lam)
print('coarse',best)
r,T0,l0=best
for T in [t for t in G if abs(t-T0)<=F(6,100)]:
    for lam in L:
        r=nthr(2,3,'1/2',T,lam)
        if r and r<best[0]: best=(r,T,lam)
print('refined',best, ok(2,3,'1/2',best[0],best[1],best[2])[1]['bs'])
