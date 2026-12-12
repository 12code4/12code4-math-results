# hall11: second, independently written checker for Theorem 8 (M >= n^2): X5/XV5 at C = 1 from the formulas of
# Theorem 7 section 4 (Decimal, 60 digits, strict, no margin; integer parameters exact), and the counting
# conditions of Prop V8 recoded (exact integers).  usage: refcheck8.py n [n ...]
import sys
from decimal import Decimal as D, getcontext
from math import isqrt
getcontext().prec=60
ONE=D(1); HALF=D('0.5')
def cb(x):
    y=ONE
    for _ in range(400): y=(2*y+x/(y*y))/3
    return y
def X_ok(T,n):                       # C = 1: sigma_n = isqrt(n)+1, k_n = floor(n/2)+1
    sg=D(isqrt(n)+1); k=D(n//2+1); s1=ONE/sg
    c1=(1/T+(1+max(2/k.sqrt(),4/k))*(1+s1)**2<=1) or (1/T+cb((1+s1)**2/D(n))+HALF*(1+s1)**2<=1)
    if not c1: return False
    Tp=T*(1+s1); ph=Tp-1 if Tp>=2 else Tp*Tp/4
    th=min(ph/2, max((Tp-HALF)/4, Tp/8))
    return th<1 and (T/sg).sqrt()/2+1/(2*(T*k).sqrt())<=(1-th)*(1/Tp).sqrt() and 1<=(1-th)*(k/Tp).sqrt()
def XV_ok(T,n):                      # C = 1: k'_n = floor(n/2)+1
    sg=D(isqrt(n)+1); k=D(n//2+1); s1=ONE/sg; eta=s1+1/(T*k)
    mu=4/k; e=max(mu.sqrt(),mu); ev=max(2*mu,3*mu.sqrt()-1); eh=max(e,ev)
    old=T>=(1+eh)/2 and 1/T-(1+eh)/(4*T*T)+(1+eh)*(1+eta)**2<=1
    new=1/T+cb((1+s1)**2/D(n))+cb((1+s1)/D(n*n))/T+HALF*(1+eta)**2<=1
    if not (T>1 and (old or new)): return False
    T2=T-HALF+1/k
    if not T2>0: return False
    T2p=T2*(1+s1); T3=T+T2*s1+1/k
    ka=1-min(T3/2, max((T3+1-HALF)/4,(T3+1)/8))
    return ka>0 and (T2/sg).sqrt()/2+3/(2*(T2*k).sqrt())<=ka*(1/T2p).sqrt() and 2<=ka*(k/T2p).sqrt()
def grid(f,n):
    return next((i for i in range(2000,12001) if f(D(i)/4000,n)),None)
def counting_ok(n):                  # Prop V8 at M = n^2 (all conditions increase with M)
    M=n*n
    if not (M*M>=2*n*(2*n-1)**2 and M**3>=8*n**3*(2*n-1)**2 and M*M>=32*n*(2*n-1)**2): return False   # S1, Ch, P2
    if not (n>=24 and 2*n*n>(n+3)**2 and n*n>324*(n+1)): return False                                 # m = 2
    if not (3*M>=2*n*(n+1) and 21*M>=16*n*(n+6)): return False                                       # m>=3, l<=1
    if not (9*M>=4*n*(2*n-1)+144*n): return False                                                     # m>=78 (A=8)
    for l in range(2,78):            # m>=3, l = |V_low| >= 2: some union bound >= k at the worst k
        k=min(2*n,n+l*(l+1)//2)
        if 2*M>=(k-1)*(k+2): continue
        if l>=3 and k*k<=3*M and 21*M>=8*k*(k+5): continue
        good=False
        for A in range(2,41):        # Lemma I_A inside (M/k,k): b bins of ratio A/(A-1), K<=min(A,ceil(l/b)) values
            b=0
            while A**b*M<(A-1)**b*k*k: b+=1
            for K in range(2,min(A,-(-l//max(b,1)))+1):
                # (M/k)(K-K(K-1)/(2A)) - K(K+1)/2 > k-1   <=>  M(2AK-K(K-1)) > 2Ak(k-1) + A k K(K+1)
                if M*(2*A*K-K*(K-1))>2*A*k*(k-1)+A*k*K*(K+1): good=True; break
            if good: break
        if not good:
            for A in range(2,41):    # Lemma I_A on bins of (tau,2n), m >= l values
                b=0
                while A**b*M<(A-1)**b*4*n*n: b+=1
                for K in range(2,min(A,-(-l//b))+1):
                    if M*(2*A*K-K*(K-1))>4*A*n*(k-1)+2*A*n*K*(K+1): good=True; break
                if good: break
        if not good: return False
    return True
for a in sys.argv[1:]:
    n=int(a)
    print(n,"X grid",grid(X_ok,n),"XV grid",grid(XV_ok,n),"counting",counting_ok(n),flush=True)
