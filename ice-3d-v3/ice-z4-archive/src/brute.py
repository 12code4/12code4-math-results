import sys, itertools, numpy as np, subprocess, os
def load(g):
    L=open(g).read().split(); n,D,m=map(int,L[:3]); E=[(int(L[3+2*i]),int(L[4+2*i])) for i in range(m)]; return n,D,E
def brute_T(n,D,E):
    T=np.zeros((2**n,2**n))
    cnt={}
    for o in itertools.product((0,1),repeat=len(E)):
        indeg=[0]*n
        for (u,v),b in zip(E,o): indeg[v if b else u]+=1
        c=tuple(x-D//2 for x in indeg)
        if all(abs(x)<=1 for x in c): cnt[c]=cnt.get(c,0)+1
    # index: site n-1 least significant bit
    def bits(i): return [(i>>(n-1-s))&1 for s in range(n)]
    for ia in range(2**n):
        a=bits(ia)
        for ib in range(2**n):
            b=bits(ib); c=tuple(b[s]-a[s] for s in range(n))
            T[ib,ia]=cnt.get(c,0)   # (Tv)(b)=sum_a T(a,b) v(a); T(a,b) symmetric anyway
    return T
g=sys.argv[1]; n,D,E=load(g); T=brute_T(n,D,E)
rng=np.random.default_rng(1); v=rng.random(2**n)
v.tofile('/tmp/vin.bin'); subprocess.run(['./ice_tm',g,'0','/tmp/vin.bin','apply','/tmp/vout.bin'],check=True)
w=np.fromfile('/tmp/vout.bin'); print("max abs diff", np.max(np.abs(w-T@v)), "sym", np.max(np.abs(T-T.T)))
ev=np.linalg.eigvalsh(T); print("rho",ev.max(),"rho^(1/n)",ev.max()**(1/n), "min eig", ev.min())
