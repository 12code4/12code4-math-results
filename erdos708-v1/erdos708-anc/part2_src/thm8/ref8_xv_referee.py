# Referee: X5/XV5 parts of Theorem 7's checker (refcheck7_ref.py) at C = 1, side conditions bypassed.
import sys; sys.argv=sys.argv[:1]
sys.path.insert(0,'../thm7')
import refcheck7_ref as R
from decimal import Decimal as D
from fractions import Fraction as F
C=D(1)
def parts(n):
    sig,kn,kp=R.R6.params(F(1),n)
    a=next((i for i in range(2000,12001) if R.x7(C,C*i/4000,sig,kn,n)),None)
    b=next((i for i in range(2000,12001) if R.xv7(C,C*i/4000,sig,kp,n)),None)
    return a,b
for n in (567,568,1680,1681,1682,1688,3362,16810):
    print(n,parts(n),flush=True)
