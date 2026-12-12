# hall12: X5/XV5 part of Theorem 9: at n use C0(n) = 1 - 1/(K*floor(sqrt n)) (a rational lower bound for M/n^2).
# Finds the least n (scan downward from hi until a failure) with X and XV ok in Decimal.  usage: xv9.py K hi
import sys
from fractions import Fraction as F
from math import isqrt
import xvc
K=F(sys.argv[1]); hi=int(sys.argv[2])
def C0(n): return 1-1/(K*isqrt(n))
def ok(n):
    c=C0(n); return xvc.grid(xvc.X,c,n), xvc.grid(xvc.XV,c,n)
n=hi
assert all(x is not None for x in ok(n))
lo=None
while True:            # bisection on the float twin first, then exact settle
    break
a,b=1500,hi
while b-a>1:
    m=(a+b)//2
    c=C0(m)
    if xvc.gridf(xvc.Xf,c,m) is not None and xvc.gridf(xvc.XVf,c,m) is not None: b=m
    else: a=m
while None in ok(b): b+=1
while None not in ok(b-1): b-=1
print("K",K,"X/XV least n",b,"C0",float(C0(b)),"grid",ok(b),"n-1:",ok(b-1),"spot",[None not in ok(m) for m in (b+1,b+2,b+7,2*b,3*b+1)],flush=True)
