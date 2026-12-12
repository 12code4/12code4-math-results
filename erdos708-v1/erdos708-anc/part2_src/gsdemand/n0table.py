# hall10: least n0(c) with the hypotheses of S1, Ch, P2, Gm(m=3,4) at every M >= c n^2, n >= n0 (exact integers).
# All hypotheses are increasing in M, so M = ceil(c n^2) is the binding case; n0 - 1 fails; spot check n0..50*n0.
from fractions import Fraction as F
import math, sys
def ceilc(c,n): return -(-(c.numerator*n*n)//c.denominator)
def K_sqrt(n,M,K): return M*M >= 2*n*(2*n-1)**2*K*K        # floor(a*/sqrt M) >= K
def K_2n(n,M,K):   return M**3 >= 2*n*(2*n-1)**4*K*K       # floor(a*/(2n-1)) >= K
def S1(n,M): return K_sqrt(n,M,1)
def Ch(n,M): return M**3 >= (2*n)**3*(2*n-1)**2
def Gm(m):
    E=2**(m-1)-1; D=m*(m+1)//2
    return lambda n,M: K_sqrt(n,M,D+E) and K_2n(n,M,E) and Ch(n,M)
conds={'S1':S1,'Ch':Ch,'P2':Gm(2),'G3':Gm(3),'G4':Gm(4),'G6':Gm(6),'G10':Gm(10)}
cs=[F(x) for x in sys.argv[1].split(',')]
print("c  "+"  ".join(f"{k:>10}" for k in conds))
for c in cs:
    row=[]
    for k,f in conds.items():
        n=2
        while not f(n,ceilc(c,n)): n+=1 if n<1000 else max(1,n//1000)
        # back off to the least n
        while n>2 and f(n-1,ceilc(c,n-1)): n-=1
        ok=all(f(x,ceilc(c,x)) for x in list(range(n,n+200))+[2*n,3*n+1,10*n,50*n])
        assert not f(n-1,ceilc(c,n-1)) and ok, (c,k,n)
        row.append(n)
    print(f"{str(c):>5} "+"  ".join(f"{x:>10}" for x in row),flush=True)
