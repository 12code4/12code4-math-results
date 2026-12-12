from mpmath import mp, mpf, sqrt, cbrt
from fractions import Fraction as F
mp.dps=50
Tgrid=[mpf(i)/100 for i in range(110,401)]
def x6(n,c,T):
    M=c*n*n; sig=sqrt(M/n); X=1/cbrt(M); eta=min(1/sig,X/(1-X)); A0=1+eta
    om=cbrt((1+1/sig)/M); omp=min(om,1/(cbrt(M)-1))
    a0=n*omp**2+A0**2/2; ts=c/2
    if not (c<=T*(1+eta)): return False
    if not (a0<1 and a0+(1-A0*ts/2)/T<1): return False
    Yh=T*n*(1+eta); tau=M/(2*n)
    Psi= tau*(Yh-tau) if Yh>=2*tau else Yh**2/4
    th=Psi/(2*M)
    if not th<1: return False
    return max(sqrt(Yh), Yh*M**(-mpf(1)/6)/2+M**(mpf(1)/6)/2) <= (1-th)*sqrt(M)
def passes(n,c): return any(x6(n,c,T) for T in Tgrid)
import sys
for cs in ['0.99','0.95','0.9','0.85','0.8','0.77','0.75','0.7','2/3','0.65','0.6','0.55','0.5','0.49']:
    c=mpf(F(cs).numerator)/F(cs).denominator
    lo=60
    n=lo
    while not passes(n,c): n+=1
    # confirm monotone on a window
    bad=[m for m in range(n,n+60) if not passes(m,c)]
    print(cs,n,'fails at n0-1:',not passes(n-1,c),'gaps',bad[:5],flush=True)
