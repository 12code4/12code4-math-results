# hall12: second checker for the X5/XV5 rows at C < 1, using the lab's independently written
# thm7/refcheck9.py (Xok, XVok, P: Theorem 7 section 4 formulas, general C) imported read-only.
# Same T grid as xvc.py: T = i/4000.  usage: ref_xv.py C:nX:nV [...]
import sys, os
args=sys.argv[1:]; sys.argv=sys.argv[:1]
sys.dont_write_bytecode=True
sys.path.insert(0,'../thm7')
import refcheck9 as R
from decimal import Decimal as D
from fractions import Fraction as F
def g(f,Cf,n,which):
    C=D(Cf.numerator)/D(Cf.denominator); sig,kn,kp=R.P(Cf,n); k=D(kn if which=='X' else kp)
    return next((i for i in range(2000,12001) if f(C,D(i)/4000,n,sig,k)),None)
for a in args:
    c,nx,nv=a.split(':'); Cf=F(c); nx=int(nx); nv=int(nv)
    print(c,"X",nx,g(R.Xok,Cf,nx,'X'),"X n0-1",g(R.Xok,Cf,nx-1,'X'),"| XV",nv,g(R.XVok,Cf,nv,'V'),"XV n0-1",g(R.XVok,Cf,nv-1,'V'),flush=True)
