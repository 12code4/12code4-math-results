import sys
sys.path.insert(0,'.')
from rowD import *
from fractions import Fraction as Fr
from runA import scan
q,ex,c=2,3,Fr(1,2)
R=Row(q,ex,c,39361); print('bstar',R.bst,float(R.bst),'tstar',float(R.tst))
print('pass 39361 (2.49,0) fix:',R.C1(Fr(249,100),False),R.C2(Fr(249,100),0),' with b>=1/2:',R.C1(Fr(249,100),True))
print('a0,a1,a2',R.a0,R.a1,R.a2)
for n in [39360,39361]:
    cnt,p=scan(q,ex,c,n,1.5,6,False); print(n,cnt,p[:10])
for n in [39362,39368,78722,393610,39361000, 10**9, 10**12]:
    R=Row(q,ex,c,n); print(n, R.ok(Fr(249,100),0,False))
