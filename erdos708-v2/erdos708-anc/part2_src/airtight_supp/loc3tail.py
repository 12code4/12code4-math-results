from fractions import Fraction as Fr
from math import comb
r=Fr(113,100); K=17; c=Fr(1,2)
B1=next(b for b in range(1,100) if r**b>2/c); B2=next(b for b in range(1,100) if r**b>1/c)
H=1+B1*(K-1); D=lambda b: 1+B1*(K-1)+comb(b*(K-1)+1,2)
print('B1,B2,H,maxDb',B1,B2,H,max(D(b) for b in range(1,B2+1)))
def quad_ok(f, N):
    # f: function n->Fraction, quadratic; positive leading coeff, vertex<=N, f(N)>=0
    a0=f(0); a1=f(1); a2=f(2)
    A=(a2-2*a1+a0)/2; Bc=a1-a0-A
    if A<=0: return False
    return -Bc/(2*A)<=N and f(N)>=0
def conds(N):
    out={}
    out['T1']= r**B1>=(2/c)*(1+Fr(1,N)) and r**B2>=(1+Fr(3,N))/c
    q=Fr(K*K,4)  # also test floor
    def phi(n, q=q):
        t=c*n/2-1; h=r-1
        return K*K*t*t-(2*n-1)*(K*t+K*(K-1)+2*t*q*h)
    out['T2']=quad_ok(phi,N); out['T2floor']=quad_ok(lambda n: phi(n,Fr(K*K//4)),N)
    out['R2b']=all(4*c*r**(b-1)*N*N>=(N+D(b)+3)**2 for b in range(1,B2+1))
    out['R1a']=4*c*N*N>=(N+H+2)**2
    t0=lambda n: c*n*n/(n+H-1)-1
    al=t0(N)/N; be=Fr((N+H-1)*(N+H+2),1)/(2*c*N*N)-1
    ok=True
    for Kp in (3,H-1):
        g=lambda n: Kp*Kp*al*al*n*n-(n+Kp)*(Kp*al*n+Kp*(Kp-1)+al*n*Kp*Kp*be/2)
        ok=ok and quad_ok(g,N)
    out['R1b']=ok
    return out
for N in (5276,5277):
    print(N, conds(N))
