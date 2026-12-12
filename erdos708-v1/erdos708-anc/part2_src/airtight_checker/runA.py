import sys, time
sys.path.insert(0,'.')
from rowD import *
from fractions import Fraction as Fr
def scan(q,ex,c,n,Tlo,Thi,b_half):
    R=Row(q,ex,c,n)
    cnt={'T':0,'F':0,'?':0}; passes=[]
    for T in grid(Tlo,Thi):
        c1=R.C1(T,b_half)
        for lam in LAMS:
            r=AND(c1,R.C2(T,lam))
            cnt[r]+=1
            if r!='F': passes.append((float(T),float(lam),r))
    return cnt,passes
t=time.time()
for (q,ex,c,n0,T,lam,Tlo,Thi) in [(3,3,Fr(1,2),1391829,Fr(76,25),0,2,5),(4,3,Fr(1,2),63735044,Fr(373,100),0,2,6),
    (3,1,Fr(7,10),188716,Fr(291,100),0,2,5),(4,1,Fr(11,20),33043156,Fr(369,100),0,2,6),
    (3,1,Fr(2,3),258744,Fr(293,100),0,2,5),(3,1,Fr(13,20),309861,Fr(59,20),0,2,5),(3,1,Fr(3,5),501650,Fr(149,50),0,2,5),(3,1,Fr(11,20),826450,Fr(301,100),0,2,5)]:
    R=Row(q,ex,c,n0)
    print((q,ex,c,n0),'pass at row point:',R.C1(T),R.C2(T,lam), 'bstar',float(R.bst))
    cnt,p=scan(q,ex,c,n0-1,Tlo,Thi,True)
    print('  n0-1 grid',cnt,p[:5])
    cnt,p=scan(q,ex,c,n0,Tlo,Thi,True)
    print('  n0 grid',cnt,p[:3])
print(time.time()-t)
