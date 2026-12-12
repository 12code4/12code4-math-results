# Referee: X5/XV5 for C <= 1 with the Theorem 7 referee checker (thm7/refcheck7_ref.py), T grid i/4000, i = 2000..12000.
import sys; args=sys.argv[1:]; sys.argv=sys.argv[:1]
sys.path.insert(0,'../thm7')
import refcheck7_ref as R
from decimal import Decimal as D
from fractions import Fraction as F
def parts(Cf,n):
    C=D(Cf.numerator)/D(Cf.denominator)
    sig,kn,kp=R.R6.params(Cf,n)
    a=next((i for i in range(2000,12001) if R.x7(C,D(i)/4000,sig,kn,n)),None)
    b=next((i for i in range(2000,12001) if R.xv7(C,D(i)/4000,sig,kp,n)),None)
    return a,b
for arg in args:
    c,n=arg.split(':'); print(c,n,parts(F(c),int(n)),flush=True)
