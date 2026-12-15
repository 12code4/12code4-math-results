# Square ice (2D): compare the periodic-cycle bound rho(T_{C_L})^(1/L) with the
# free (dangling-edge) strip value rho(Y_L)^(1/L), which reflection positivity
# (chessboard estimate) would also give as an upper bound.
import numpy as np, itertools
def T(L, periodic):
    m = L if periodic else L+1     # in-plane edges: (i,i+1); free adds dangling at both ends
    N=1<<L; M=np.zeros((N,N))
    for o in range(1<<m):
        ind=[0]*L
        if periodic:
            for i in range(L):
                j=(i+1)%L
                if o>>i&1: ind[j]+=1
                else: ind[i]+=1
        else:
            # edge k (0..L): between site k-1 and k; k=0 dangling at site 0, k=L dangling at site L-1
            for k in range(L+1):
                bit=o>>k&1   # 1 = points +x
                if k==0:   ind[0]+= bit
                elif k==L: ind[L-1]+= 1-bit
                else:
                    if bit: ind[k]+=1
                    else: ind[k-1]+=1
        # need in-plane in-degree 1 - a + b at each site
        for a in range(N):
            b=0; ok=True
            for s in range(L):
                x=ind[s]-1+((a>>s)&1)
                if x not in (0,1): ok=False;break
                b|=x<<s
            if ok: M[a,b]+=1
    return M
for L in range(2,11):
    rp=max(abs(np.linalg.eigvalsh(T(L,True)))) if L>=3 else float('nan')
    rf=max(abs(np.linalg.eigvalsh(T(L,False))))
    print(L, "periodic %.6f"%(rp**(1/L)), " free %.6f"%(rf**(1/L)), "  Lieb 1.539601")
