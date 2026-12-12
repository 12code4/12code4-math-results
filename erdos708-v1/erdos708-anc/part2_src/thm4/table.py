# n0(C) for Theorem 4: least n such that some T on the grid satisfies all conditions at (sigma_n, k_n, eps_n); floats with 1e-9 margin.
import math
MARG=1e-9
def conds(C,T,n):
    sig=math.floor(math.sqrt(C*n))+1; k=math.floor(n*math.sqrt(C)/2)+1
    eps=max(2/math.sqrt(k),4/k); es=(1+2/C)*eps; eta=1/sig+1/(T*k)
    if 1/T+(1+es)*(1+eta)**2/C>1-MARG: return False            # (J1*)
    Tp=T*(1+1/sig); th=Tp/(2*C)                                 # beta-only case 2
    if th>=1-MARG: return False
    if 0.5*math.sqrt(T/sig)+0.5/math.sqrt(T*k)>(1-th)*math.sqrt(C/Tp)-MARG: return False
    if 1>(1-th)*math.sqrt(C*k/Tp)-MARG: return False
    T2=T-C/2+1/k; T2p=T2*(1+1/sig); ka=1-T2p/(2*C)-1/C         # v case 2
    if T2<=0 or ka<=MARG: return False
    if 0.5*math.sqrt(T2/sig)+1.5/math.sqrt(T2*k)>ka*math.sqrt(C/T2p)-MARG: return False
    if 2>ka*math.sqrt(C*k/T2p)-MARG: return False
    return True
def side(C,n): return C*n*n>=1.6*n*n+4*n and C*n*n>=(n+5)*(2*n-1)/2 and C*n*n>(n+1)**2 and n>=4
def ok(C,n):
    if not side(C,n): return None
    for i in range(2000,10001):
        T=C*i/4000
        if conds(C,T,n): return T
    return None
print("C* = (11+sqrt(41))/10 =",(11+math.sqrt(41))/10)
for C in [2.5,2.25,2.1,2.0,1.95,1.9,1.85,1.8,1.78,1.76,1.75,1.745]:
    lo,hi=4,4
    while ok(C,hi) is None and hi<10**13: hi*=2
    if ok(C,hi) is None: print("C",C,"no n0 below 1e13"); continue
    while hi-lo>1:
        mid=(lo+hi)//2
        if ok(C,mid) is None: lo=mid
        else: hi=mid
    if ok(C,4) is not None: hi=4
    # monotonicity spot check
    mono=all(ok(C,m) is not None for m in [hi+1,hi+2,hi+7,2*hi,3*hi+1,10*hi,97*hi+3])
    print("C",C,"n0",hi,"T",round(ok(C,hi),5),"n0-1 fails:",ok(C,hi-1) is None,"spot-monotone:",mono)
