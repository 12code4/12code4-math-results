# independent brute force of (T w)(a) from the Cayley-graph definition
import numpy as np, sys, itertools
def brute_Tw(m,k,w):
    n=m*k
    edges=[]
    for j in range(k):
        for i in range(m):
            x=i+m*j
            edges.append((x,((i+1)%m)+m*j))
            edges.append((x,i+m*((j+1)%k)))
    E=len(edges)
    O=np.arange(1<<E,dtype=np.int64)
    indeg=np.zeros((1<<E,n),dtype=np.int8)
    for e,(u,v) in enumerate(edges):
        bit=((O>>e)&1).astype(np.int8)
        indeg[:,v]+=bit      # bit 1: head at v
        indeg[:,u]+=1-bit
    d=indeg-2
    code=((d+2).astype(np.int64)*(5**np.arange(n,dtype=np.int64))).sum(1)
    uc,cnt=np.unique(code,return_counts=True)
    A=np.arange(1<<n,dtype=np.int64)
    abits=((A[:,None]>>np.arange(n))&1)
    res=[0]*(1<<n)
    res=np.zeros(1<<n,dtype=object)
    for c,ct in zip(uc,cnt):
        dd=np.array([(c//5**s)%5-2 for s in range(n)])
        bb=abits+dd
        ok=np.all((bb>=0)&(bb<=1),axis=1)
        bidx=(bb*(1<<np.arange(n))).sum(1)
        for a in np.nonzero(ok)[0]:
            res[a]+=int(ct)*int(w[bidx[a]])
    return res
if __name__=="__main__":
    m,k=int(sys.argv[1]),int(sys.argv[2]); n=m*k
    rng=np.random.default_rng(1)
    w=rng.integers(0,2**40,size=1<<n,dtype=np.uint64)
    w.tofile(f'w_{m}{k}.bin')
    import subprocess
    subprocess.run(['./rtw',str(m),str(k),f'w_{m}{k}.bin',f'tw_{m}{k}.bin'],check=True,capture_output=True)
    raw=np.fromfile(f'tw_{m}{k}.bin',dtype='<u8').reshape(-1,2)
    tw=[int(lo)+(int(hi)<<64) for lo,hi in raw]
    br=brute_Tw(m,k,[int(x) for x in w])
    print(m,k,'match' if all(int(br[a])==tw[a] for a in range(1<<n)) else 'MISMATCH')
