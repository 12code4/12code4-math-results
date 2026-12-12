# High-precision recheck of table.py (Decimal, 60 digits, NO margin: strict inequalities as in the notes).
import sys
from decimal import Decimal as D, getcontext
getcontext().prec=60
def isqrt_floor(x):  # floor(sqrt(x)) for Decimal x>=0
    s=int(x.sqrt())
    while D(s+1)*(s+1)<=x: s+=1
    while D(s)*s>x: s-=1
    return s
def conds(C,T,n):
    sig=isqrt_floor(C*n)+1; k=int((n*C.sqrt()/2).to_integral_value(rounding="ROUND_FLOOR"))+1
    eps=max(2/D(k).sqrt(),D(4)/k); es=(1+2/C)*eps; eta=D(1)/sig+1/(T*k)
    if not (1/T+(1+es)*(1+eta)**2/C<1): return False
    Tp=T*(1+D(1)/sig); th=Tp/(2*C)
    if not th<1: return False
    if not (D('0.5')*(T/sig).sqrt()+D('0.5')/(T*k).sqrt()<=(1-th)*(C/Tp).sqrt()): return False
    if not (1<=(1-th)*(C*k/Tp).sqrt()): return False
    T2=T-C/2+D(1)/k; 
    if T2<=0: return False
    T2p=T2*(1+D(1)/sig); ka=1-T2p/(2*C)-1/C
    if ka<=0: return False
    if not (D('0.5')*(T2/sig).sqrt()+D('1.5')/(T2*k).sqrt()<=ka*(C/T2p).sqrt()): return False
    if not (2<=ka*(C*k/T2p).sqrt()): return False
    return True
def side(C,n): return C*n*n>=D('1.6')*n*n+4*n and C*n*n>=D((n+5)*(2*n-1))/2 and C*n*n>(n+1)**2 and n>=4
def ok(C,n):
    if not side(C,n): return None
    for i in range(2000,10001):
        T=C*i/4000
        if conds(C,T,n): return T
    return None
for Cs,n0 in [(a.split(':')[0],int(a.split(':')[1])) for a in sys.argv[1:]]:
    C=D(Cs)
    print("C",Cs,"n0",n0,"ok(n0) T=",ok(C,n0),"ok(n0-1)=",ok(C,n0-1),"spot",[ok(C,m) is not None for m in (n0+1,n0+3,2*n0,5*n0+1,20*n0)],flush=True)
