import numpy as np, sys
from auto import build
def rho(k, d, it=3000):
    st,u,f,r,c = build(k, dcap=d)
    n=len(st); r=np.array(r); c=np.array(c)
    f=np.array(f); u=np.array(u)
    hf = f>=0
    def mv(x):
        y=np.bincount(r, weights=x[c], minlength=n)
        y[hf]+= (2*d-2*u[hf])*x[f[hf]]
        return y
    def walks(N):
        v=np.zeros(n); v[0]=1; out=[]
        # a_N = e0^T M^N 1 ; compute M^N 1
        x=np.ones(n)
        for i in range(N):
            x=mv(x); out.append(int(round(x[0])))
        return out
    x=np.ones(n)
    for i in range(it):
        y=mv(x); lam=y.max()/1; x=y/np.linalg.norm(y)
    y=mv(x); return n, (y/x).max(), walks(k)
for k,d in [(10,2),(8,3),(12,3),(12,4)]:
    print(k,d,rho(k,d))
