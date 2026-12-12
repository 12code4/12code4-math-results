# Referee's own checker for Props D2n / D2c / D1 (hall13 notes section 3), written from the formulas in the note.
# Decimal 60 digits. Real form: M = c n^2, floors removed in the unfavourable direction, sigma = sqrt(M/kmax).
import sys
from decimal import Decimal as D, getcontext
getcontext().prec=60
def cbrt(x): return x**(D(1)/3)
def R(prop,c,n,T):
    n=D(n); M=c*n*n; tau=M/(2*n)
    if prop=='D2n': kmax=n+3; kmin=M/(2*n-1); Lmin=2*(M/(2*n-1)-1); u=D(4); dmin=D(1)/3
    elif prop=='D2c': kmax=n+3; kmin=2*M/(2*n-1)-1; Lmin=2*M/(2*n-1)-1; u=D(2); dmin=D(1)/2
    else: kmax=n+1; kmin=M.sqrt()-1; Lmin=M.sqrt()-1; u=D(2); dmin=D(1)/2
    sig=(M/kmax).sqrt(); om=cbrt((1+1/sig)/M)
    if prop=='D2n':
        J=1/T+D(2)/(3*T*T)+kmax*om*om+3*om/T+2/(T*T*kmin)+(kmax/(2*n))*(1+1/sig+2/(T*kmin))**2
    else:
        J=1/T+kmax*om*om+om/T+(kmax/(2*n))*(1+1/sig+1/(T*kmin))**2
    if not J<1: return False
    Yh=(T*kmax-Lmin)*(1+1/sig)
    th=(Yh-tau)/(4*n) if Yh>=2*tau else Yh*Yh/(8*M)
    if not th<1: return False
    return (u/2)*(Yh/sig.sqrt()+Yh.sqrt())<=(1-th)*dmin*M.sqrt()
def first_T(prop,c,n): return next((i for i in range(200,401) if R(prop,c,n,D(i)/100)),None)
for arg in sys.argv[1:]:
    prop,cs,n=arg.split(':'); c=D(cs); n=int(n)
    print(prop,cs,n,'T index at n:',first_T(prop,c,n),' at n-1:',first_T(prop,c,n-1),flush=True)
