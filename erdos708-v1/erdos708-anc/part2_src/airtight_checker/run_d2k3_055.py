import sys, time
sys.path.insert(0, sys.argv[1])
from fractions import Fraction as F
from rowD import Row
from runA import scan
t=time.time(); c=F(11,20)
R=Row(2,3,c,26071); print('bstar', R.bst, float(R.bst), '>=1/2:', R.bst>=F(1,2))
print('rowD (intervals, released (C1) with b*>=1/2) n=26071 at (247/100,0):', R.C1(F(247,100),True), R.C2(F(247,100),0))
for n in (26070,26071):
    cnt,p=scan(2,3,c,n,1.5,6,True); print('rowD grid T in [1.50,6.00] x 5 lam, n=%d:'%n, cnt, p[:3])
for n in (52142, 260710, 26071000, 10**9, 10**12):
    R=Row(2,3,c,n); print('rowD n=%d at (247/100,0):'%n, R.C1(F(247,100),True), R.C2(F(247,100),0))
import importlib.util, io, contextlib
spec=importlib.util.spec_from_file_location('fracD', sys.argv[1]+'/fracD.py'); m=importlib.util.module_from_spec(spec)
src=open(sys.argv[1]+'/fracD.py').read().split("print('pass 39361")[0]
exec(compile(src,'fracD','exec'), m.__dict__)
print('fracD exact n=26071 at (247/100,0):', m.ev(2,3,c,26071,F(247,100),F(0))[:4])
bad=[]
for i in range(150,601):
    for lam in (F(0),F(1,4),F(1,2),F(3,4),F(1)):
        r=m.ev(2,3,c,26070,F(i,100),lam)
        if not (r[1] or r[3]): bad.append((i,lam))
print('fracD exact n=26070: grid points not certified false:', len(bad), bad[:5])
print('%.0f s'%(time.time()-t))
