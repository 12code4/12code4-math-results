# 2D control: square ice (in-degree 2 of 4). Transfer along axis 2, cross-section j sites in a row
# with free (dangling) ends or periodic. T(a,b) = # orientations of horizontal edges (incl. dangling)
# with horizontal in-degree 1 - a_s + b_s at site s.
import itertools, numpy as np
from math import log, exp
def T(j, periodic):
    N = 1<<j; M = np.zeros((N,N))
    nh = j if periodic else j+1   # horizontal edges; free: edges 0..j, edge i between site i-1 and i
    for hs in itertools.product([0,1], repeat=nh):   # 1 = points right
        hin=[]
        for s in range(j):
            if periodic: L = hs[s]; R = hs[(s+1)%j]   # edge s: between s-1 and s (wrap)
            else: L = hs[s]; R = hs[s+1]
            hin.append(L + (1-R))
        # need hin_s = 1 - a_s + b_s
        opts=[]
        for h in hin:
            o=[]
            for a in (0,1):
                for b in (0,1):
                    if 1-a+b==h: o.append((a,b))
            opts.append(o)
        for combo in itertools.product(*opts):
            ai=sum(ab[0]<<i for i,ab in enumerate(combo)); bi=sum(ab[1]<<i for i,ab in enumerate(combo))
            M[ai,bi]+=1
    return M
rho=lambda M: max(abs(np.linalg.eigvals(M)))
lieb=(4/3)**1.5
print("Lieb", lieb)
for p in (2,4,6):
  for r in (1,2,3):
    if p+2*r>12: continue
    lb=(log(rho(T(p+2*r,False)))-log(rho(T(2*r,False))))/p
    print(p,r,exp(lb))
for j in (4,6,8,10): print("periodic upper", j, rho(T(j,True))**(1/j))
