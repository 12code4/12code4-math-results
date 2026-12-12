from fractions import Fraction as F
import math
def thr(c,cond,ceil):
    last=None
    for n in range(1,5000):
        M=c*n*n
        if ceil: M=F(math.ceil(M))
        if not cond(n,M): last=n
    return last+1
S1=lambda n,M: M*M>=2*n*(2*n-1)**2
Ch=lambda n,M: M**3>=(2*n)**3*(2*n-1)**2
L116=lambda n,M: M**3>=2*n*(2*n-1)**4 and M*M>=8*n*(2*n-1)**2
for cs in ['7/10','2/3','13/20','3/5','11/20','1/2','49/100']:
    c=F(cs)
    print(cs,'S1',thr(c,S1,0),thr(c,S1,1),'Ch',thr(c,Ch,0),thr(c,Ch,1),'L11.6',thr(c,L116,0),thr(c,L116,1))
