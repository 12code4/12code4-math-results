# Second, independent evaluation in exact rational interval arithmetic (integer roots, outward rounding).
from fractions import Fraction as F
from math import isqrt
S=10**40
def iroot(N,k):  # floor of N^(1/k), N>=0 int
    if N<2: return N
    x=1<<((N.bit_length()+k-1)//k)
    # Newton
    x=max(x,1)
    while True:
        y=((k-1)*x+N//x**(k-1))//k
        if y>=x: break
        x=y
    while x**k>N: x-=1
    while (x+1)**k<=N: x+=1
    return x
class J:
    def __init__(s,lo,hi=None):
        lo=F(lo); hi=F(lo if hi is None else hi); assert lo<=hi
        D=10**50
        if lo.denominator>D: lo=F((lo.numerator*D)//lo.denominator,D)
        if hi.denominator>D: hi=F(-((-hi.numerator*D)//hi.denominator),D)
        s.lo=lo; s.hi=hi
    def __add__(s,o): o=o if isinstance(o,J) else J(o); return J(s.lo+o.lo,s.hi+o.hi)
    __radd__=__add__
    def __neg__(s): return J(-s.hi,-s.lo)
    def __sub__(s,o): o=o if isinstance(o,J) else J(o); return s+(-o)
    def __rsub__(s,o): return J(o)-s
    def __mul__(s,o):
        o=o if isinstance(o,J) else J(o); p=[s.lo*o.lo,s.lo*o.hi,s.hi*o.lo,s.hi*o.hi]; return J(min(p),max(p))
    __rmul__=__mul__
    def inv(s): assert s.lo>0 or s.hi<0; return J(1/s.hi,1/s.lo)
    def __truediv__(s,o): o=o if isinstance(o,J) else J(o); return s*o.inv()
    def __rtruediv__(s,o): return J(o)*s.inv()
def root(x,k):  # x: J positive
    def lo(v): return F(iroot(int(v*S**k),k),S) if v>0 else F(0)  # floor(v*S^k) then root floor -> lower bound
    def hi(v):
        N=-((-v.numerator*S**k)//v.denominator); r=iroot(N,k)
        if r**k<N: r+=1
        return F(r,S)
    return J(lo(x.lo),hi(x.hi))
def jmin(a,b): return J(min(a.lo,b.lo),min(a.hi,b.hi))
def jmax(a,b): return J(max(a.lo,b.lo),max(a.hi,b.hi))
def ev(q,ex,c,n,T,lam,Ns=1000):
    delta={2:F(1,3),3:F(4,15),4:F(8,35)}[q]; u=2**q; e=u-1; P2=F(q*(q-1),3)
    n=F(n); M=J(c*n*n); kmax=n+ex; tau=M/(2*n); yo=M/(2*n-1)
    m3=root(M,3); X=1/m3; sig=root(M/kmax,2)
    eta=jmin(1/sig, X/(1-X)); om=root((1+1/sig)/M,3); omp=jmin(om,1/(m3-1))
    kmin=yo; Lmin=q*(yo-1); lamn=J(kmax/(2*n)); A0=1+eta; A1=q/kmin
    ts=c*Ns/(2*(Ns+ex)); bs=q*c*Ns*Ns/((2*Ns-1)*(Ns+ex))
    a0=kmax*omp*omp+lamn*A0*A0; a1=1+(2*q-1)*omp+2*lamn*A0*A1-ts/2; a2=P2+q*(q-1)/kmin+lamn*A1*A1-bs*(bs-ts)/2
    assert a1.lo>0 and a2.lo>0
    x=F(1)/T; fT=a0+a1*x+a2*x*x
    C1=(a0.hi<1 and fT.hi<1); C1false=(a0.lo>=1 or fT.lo>=1)
    U=lam+(1-lam)*u; b=e+1-U/2; Yh=(T*kmax-Lmin)*(1+eta)
    if Yh.hi<=0: return C1,C1false,True,False
    assert Yh.lo>0
    if Yh.lo>=2*tau.hi: Psi=tau*(Yh-tau)
    elif Yh.hi<2*tau.lo: Psi=Yh*Yh/4
    else: raise Exception('Psi straddle')
    th=Psi/(2*M); kap=delta*(1-th*(1-lam))-th*lam
    m6=root(M,6); sq=root(M,2)
    lhs=jmax((e+1)*root(Yh,2), F(U,1)/2*Yh/m6+b*m6); rhs=kap*sq
    C2=(kap.lo>0 and lhs.hi<=rhs.lo); C2false=(kap.hi<=0 or lhs.lo>rhs.hi)
    return C1,C1false,C2,C2false, float(fT.hi), float(lhs.hi/rhs.lo) if kap.lo>0 else None
print('pass 39361:',ev(2,3,F(1,2),39361,F(249,100),F(0)))
bad=[]
for i in range(150,601):
    T=F(i,100)
    for lam in [F(0),F(1,4),F(1,2),F(3,4),F(1)]:
        r=ev(2,3,F(1,2),39360,T,lam)
        if not (r[1] or r[3]): bad.append((T,lam,r))
print('39360 grid points not certified false:',len(bad),bad[:5])
# also table rows
print('D3k3',ev(3,3,F(1,2),1391829,F(76,25),F(0))[:4])
print('D4k3',ev(4,3,F(1,2),63735044,F(373,100),F(0))[:4])
