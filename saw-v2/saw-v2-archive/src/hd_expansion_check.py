# Compare the PT automaton bound rho_k(Z^d) with the 1/(2d) expansion of mu (Clisby-Liang-Slade 2007, eq. (1)).
# Run from problems/saw-connective: python3 src/hd_expansion_check.py  (about 1 min, laptop-sized).
import sys, numpy as np
sys.path.insert(0,'src')
from pt_automaton import build_zd, matvec
c=[-1,-3,-16,-102,-729,-5533,-42229,-288761,-1026328,21070667,780280468]
def series(d,upto=11):
    q=2*d; return q-1+sum(a/q**(i+1) for i,a in enumerate(c[:upto]))
def rho(src,dst,n,iters=20000):
    x=np.ones(n); lo=0
    for it in range(iters):
        y=matvec(src,dst,x,n)+x
        lam=y.max(); x=y/lam
        if abs(lam-lo)<1e-15*lam and it>100: break
        lo=lam
    return lam-1
for k in [4,6,8,10]:
    print("k=",k)
    prev=None
    for d in [6,8,12,16,24,32,48,64]:
        if d< k//2: continue
        st,src,dst=build_zd(d,k)
        r=rho(src,dst,len(st))
        diff=r-series(d)
        q=2*d
        print("  d=%3d states=%6d rho=%.12f rho-series=%.3e  diff*q^%d=%.4f"%(d,len(st),r,diff,k//2-1,diff*q**(k//2-1)))
