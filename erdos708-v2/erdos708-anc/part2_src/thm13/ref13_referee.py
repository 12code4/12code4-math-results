# Referee check for Theorem 13 (hall16): Prop D4 with k_max = n + 3, from (J8)/(Q4) of Theorem 12 with k_max changed.
import sys
from decimal import Decimal as D, getcontext
from fractions import Fraction as Fr
getcontext().prec=60
def R4(c,n,T,Dk):
    n=D(n); M=c*n*n; tau=M/(2*n); kmax=n+Dk; kmin=M/(2*n-1); Lmin=4*(M/(2*n-1)-1)
    sig=(M/kmax).sqrt(); om=((1+1/sig)/M)**(D(1)/3)
    J=1/T+4/(T*T)+kmax*om*om+7*om/T+12/(T*T*kmin)+(kmax/(2*n))*(1+1/sig+4/(T*kmin))**2
    if not J<1: return False
    Yh=(T*kmax-Lmin)*(1+1/sig)
    if Yh<=0: return False
    th=tau*(Yh-tau)/(2*M) if Yh>=2*tau else Yh*Yh/(8*M)
    if not th<1: return False
    return 8*(Yh/sig.sqrt()+Yh.sqrt())<=(1-th)*D(8)/35*M.sqrt()
def first(c,n,Dk): return next((i for i in range(200,601) if R4(c,n,D(i)/100,Dk)),None)
for a in sys.argv[1:]:
    cs,n,Dk=a.split(':'); f=Fr(cs); c=D(f.numerator)/D(f.denominator); n=int(n)
    print('D4 kmax=n+%s'%Dk,cs,n,'pass T index',first(c,n,int(Dk)),'| n-1:',first(c,n-1,int(Dk)),flush=True)
