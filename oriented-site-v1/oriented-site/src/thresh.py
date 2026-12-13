import sys, time, numpy as np
from edge_chain import solve
def gain(k,p,h0=None):
    h,gmin,gmax,it = solve(k,p,iters=3000,tol=1e-11,h0=h0)
    return 0.5*(gmin+gmax), h, it
for k in map(int, sys.argv[1:]):
    t=time.time(); lo,hi=0.6,0.75; h=None
    for _ in range(22):
        mid=(lo+hi)/2; g,h,it=gain(k,mid,h)
        if g<0: lo=mid
        else: hi=mid
    print(f"k={k} p*~{lo:.6f} (last iters {it}) {time.time()-t:.1f}s", flush=True)
