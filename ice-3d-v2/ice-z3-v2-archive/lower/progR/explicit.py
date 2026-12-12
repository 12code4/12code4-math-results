# Explicit layer transfer matrix straight from the definition (enumerate all in-plane orientations).
import numpy as np, itertools, sys
def edges(R,C,vper):
    E=[]  # (u,v) with v=None for dangling; orientation bit 1 means u->v... we store as (tail_if1, head_if1)
    sid=lambda i,j: j*C+i
    for j in range(R):
        E.append((None, sid(0,j)))          # left dangling: bit1 = points +horiz = into site
        for i in range(C-1): E.append((sid(i,j), sid(i+1,j)))
        E.append((sid(C-1,j), None))        # right dangling: bit1 = out of site
    for i in range(C):
        if vper:
            for j in range(R): E.append((sid(i,j), sid(i,(j+1)%R)))
        else:
            E.append((None, sid(i,0)))
            for j in range(R-1): E.append((sid(i,j), sid(i,j+1)))
            E.append((sid(i,R-1), None))
    return E
def T_explicit(R,C,vper):
    n=R*C; E=edges(R,C,vper); m=len(E)
    T=np.zeros((2**n,2**n),dtype=np.int64)
    # enumerate in chunks
    for chunk in range(0, 2**m, 1<<20):
        o=np.arange(chunk, min(2**m, chunk+(1<<20)), dtype=np.int64)
        indeg=np.zeros((len(o),n),dtype=np.int64)
        for k,(t,h) in enumerate(E):
            bit=(o>>k)&1
            if h is not None: indeg[:,h]+=bit       # bit1: points t->h, into h
            if t is not None: indeg[:,t]+=1-bit     # bit0: points h->t, into t
        for a in range(2**n):
            av=np.array([(a>>s)&1 for s in range(n)])
            bb=indeg-2+av
            ok=np.all((bb>=0)&(bb<=1),axis=1)
            if ok.any():
                bidx=(bb[ok]*(1<<np.arange(n))).sum(axis=1)
                np.add.at(T[a], bidx, 1)
    return T
if __name__=="__main__":
    R,C,vper=map(int,sys.argv[1:4])
    T=T_explicit(R,C,vper)
    np.save(f"T_{R}_{C}_{vper}.npy",T)
    print(R,C,vper,"symmetric:",(T==T.T).all(),"rowsum1",T.sum(),"rho",max(abs(np.linalg.eigvalsh(T.astype(float)))))
