# Referee's own checker for Prop D3 (hall14 notes, Props), written from (J7) and (Q3) as stated.
# 60-digit Decimal; M = c n^2; kmax = n+1 in increasing terms, kmin = M/(2n-1) in decreasing terms.
import sys
from decimal import Decimal as D, getcontext
from fractions import Fraction
getcontext().prec=60
def R3(c,n,T):
    n=D(n); M=c*n*n; tau=M/(2*n); kmax=n+1; kmin=M/(2*n-1); Lmin=3*(M/(2*n-1)-1)
    sig=(M/kmax).sqrt(); om=((1+1/sig)/M)**(D(1)/3)
    J=1/T+2/(T*T)+kmax*om*om+5*om/T+6/(T*T*kmin)+(kmax/(2*n))*(1+1/sig+3/(T*kmin))**2
    if not J<1: return False
    Yh=(T*kmax-Lmin)*(1+1/sig)
    th=tau*(Yh-tau)/(2*M) if Yh>=2*tau else Yh*Yh/(8*M)
    if not th<1: return False
    return 4*(Yh/sig.sqrt()+Yh.sqrt())<=(1-th)*D(4)/15*M.sqrt()
def first(c,n): return next((i for i in range(300,601) if R3(c,n,D(i)/100)),None)
for a in sys.argv[1:]:
    cs,n=a.split(':'); f=Fraction(cs); c=D(f.numerator)/D(f.denominator); n=int(n)
    print(cs,n,'pass T index',first(c,n),'| n-1:',first(c,n-1),flush=True)
