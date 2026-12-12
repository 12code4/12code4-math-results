import numpy as np, sys
from fractions import Fraction
f=sys.argv[1]
w=np.fromfile(f+'.w',dtype=np.uint64); t=np.fromfile(f+'.Tw',dtype=np.uint64).reshape(-1,2)
W=[int(x) for x in w]; TW=[int(lo)+(int(hi)<<64) for lo,hi in t]
r=np.array([TW[i]/W[i] for i in range(len(W))])
# exact argmin/argmax: check candidates near float extremes exactly
def exact_ext(sign):
    order=np.argsort(sign*r)[:200]
    best=min((Fraction(TW[i],W[i])*sign for i in order))*sign
    # verify exactly over all states
    num,den=best.numerator,best.denominator
    if sign==1: assert all(TW[i]*den>=num*W[i] for i in range(len(W)))
    else: assert all(TW[i]*den<=num*W[i] for i in range(len(W)))
    return best
lo=exact_ext(1); hi=exact_ext(-1)
print(f, "rigorous: %.13f <= rho <= %.13f"%(float(lo),float(hi)))
import pickle; pickle.dump((lo,hi),open(f+'.cw.pkl','wb'))
