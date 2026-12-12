import numpy as np, itertools
def layerN(m,k):
    # dict d-tuple -> count, layer torus m x k, in-degree minus 2
    n=m*k; edges=[]
    for j in range(k):
        for i in range(m):
            x=i+m*j; edges.append((x,(i+1)%m+m*j)); edges.append((x,i+m*((j+1)%k)))
    E=len(edges); O=np.arange(1<<E,dtype=np.int64)
    ind=np.zeros((1<<E,n),dtype=np.int8)
    for e,(u,v) in enumerate(edges):
        bit=((O>>e)&1).astype(np.int8); ind[:,v]+=bit; ind[:,u]+=1-bit
    return ind-2
def Tmat(m,k):
    n=m*k; d=layerN(m,k)
    code=((d+2).astype(np.int64)*(5**np.arange(n))).sum(1)
    uc,cnt=np.unique(code,return_counts=True); N=dict(zip(uc.tolist(),cnt.tolist()))
    T=np.zeros((1<<n,1<<n),dtype=object)
    for a in range(1<<n):
        for b in range(1<<n):
            dd=[((b>>s)&1)-((a>>s)&1)+2 for s in range(n)]
            T[a,b]=N.get(sum(x*5**s for s,x in enumerate(dd)),0)
    return T
def tr_pow(T,N):
    P=np.identity(T.shape[0],dtype=object)
    for _ in range(N): P=P.dot(T)
    return sum(P[i,i] for i in range(T.shape[0]))
T22=Tmat(2,2); print('Z(2,2,N), N=2..5:',[tr_pow(T22,N) for N in range(2,6)])
T24=Tmat(2,4); print('tr T24^2',tr_pow(T24,2),'tr T24^4',tr_pow(T24,4))
print('T45-like sanity: T22 symmetric',(T22==T22.T).all(),'T24 sym',(T24==T24.T).all())
# brute Z(2,2,2): full torus 24 edges
def Zbrute(L):
    import itertools
    n=L[0]*L[1]*L[2]; idx=lambda x:x[0]+L[0]*(x[1]+L[1]*x[2]); edges=[]
    for x in itertools.product(*[range(l) for l in L]):
        for i in range(3):
            y=list(x); y[i]=(y[i]+1)%L[i]; edges.append((idx(x),idx(y)))
    E=len(edges); O=np.arange(1<<E,dtype=np.int64); ind=np.zeros((1<<E,n),dtype=np.int8)
    for e,(u,v) in enumerate(edges):
        bit=((O>>e)&1).astype(np.int8); ind[:,v]+=bit; ind[:,u]+=1-bit
    return int(np.all(ind==3,axis=1).sum())
print('brute Z(2,2,2)',Zbrute((2,2,2)))
# 2D control: square ice, width k cylinder
def T2d(k):
    # row cycle of length k; in-row in-degree 1-a+b
    from collections import Counter
    C=Counter()
    for g in range(1<<k):
        rin=tuple(((g>>((i-1)%k))&1)+1-((g>>i)&1) for i in range(k)); C[rin]+=1
    T=np.zeros((1<<k,1<<k))
    for a in range(1<<k):
        for b in range(1<<k):
            T[a,b]=C.get(tuple(1-((a>>i)&1)+((b>>i)&1) for i in range(k)),0)
    return T
for k in [2,4,6,8,10]:
    ev=np.linalg.eigvalsh(T2d(k)); print('2D k',k, max(abs(ev))**(1/k))
