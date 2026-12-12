import numpy as np, math, sys
# Theorem candidate: if W*q^(-mu) >= q-1 then lambda_d <= F(W,q)/(W q)
def Fcoef(d,q):
    c=np.array([1.0,q])
    p=np.array([1.0])
    # (1+2z+qz^2)^(d-1) by repeated squaring via convolution
    base=np.array([1.0,2.0,q]); e=d-1
    while e:
        if e&1: p=np.convolve(p,base)
        base=np.convolve(base,base); e>>=1
    return np.convolve(c,p)
def bound(d,W,q):
    c=Fcoef(d,q); j=np.arange(len(c))
    lw=np.log(W)*j - np.log(q)*j*(j-1)/2
    m=lw.max(); F=np.exp(m)*np.sum(c*np.exp(lw-m))
    return F/(W*q)
def mu(d,W,q): return q*W/(1+q*W)+(d-1)*2*W*(1+q*W)/(1+2*W+q*W*W)
def ok(d,W,q): return W*q**(-mu(d,W,q))>=q-1
def best(d):
    N=2*d; bestv=None
    for w in np.linspace(0.6,1.6,101):
        W=w/N
        # largest feasible q (bound decreasing in q? check both)
        lo,hi=1.0,1+3/N
        for _ in range(60):
            m=(lo+hi)/2
            if ok(d,W,m): lo=m
            else: hi=m
        for q in [lo]:
            v=bound(d,W,q)
            if bestv is None or v<bestv[0]: bestv=(v,w,(q-1)*N)
    return bestv
for d in [int(a) for a in sys.argv[1:]]:
    v,w,t=best(d)
    print(d, f"{v:.6f}", "w",round(w,3),"t",round(t,4), "excess*d", round((v-(2*d-3)*math.e)*d,4))
