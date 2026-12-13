import sys, time, numpy as np
from edge_chain import solve
def gain(k,p,h0=None,tol=1e-10):
    h,gmin,gmax,it = solve(k,p,iters=5000,tol=tol,h0=h0)
    return 0.5*(gmin+gmax), h, it
k=int(sys.argv[1]); p0=float(sys.argv[2]); p1=float(sys.argv[3])
t=time.time()
g0,h,it=gain(k,p0); g1,h,it=gain(k,p1,h)
print(f"k={k} g({p0})={g0:.3e} g({p1})={g1:.3e} it={it} {time.time()-t:.0f}s",flush=True)
for _ in range(6):
    p2 = p1 - g1*(p1-p0)/(g1-g0)
    g2,h,it = gain(k,p2,h)
    print(f"  p={p2:.8f} g={g2:.3e} it={it} {time.time()-t:.0f}s",flush=True)
    p0,g0,p1,g1=p1,g1,p2,g2
    if abs(g2)<1e-9: break
np.save(f"../results/h_k{k}_p{p2:.6f}.npy", h)
print(f"k={k} p*~{p2:.8f} total {time.time()-t:.0f}s",flush=True)
