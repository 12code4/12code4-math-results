import sys, gzip, numpy as np, itertools, time, os
from multiprocessing import Pool
from tvdp import tv_mod, vertex_sweep
n=int(sys.argv[2]); steps=tuple(int(x) for x in sys.argv[3].split(','))
vecfile=sys.argv[1]; out=sys.argv[4]; nA=int(sys.argv[5]) if len(sys.argv)>5 else 4
E=[(i,(i+s)%n) for i in range(n) for s in steps]
order=vertex_sweep(n,E)
# last-touched sites for the a-split
seen=[];
for (a,b) in order:
    for s in (a,b):
        if s not in seen: seen.append(s)
A=seen[::-1][:nA]
raw=gzip.open(vecfile,'rb').read()
V=np.frombuffer(raw,dtype='<u8')
assert V.size==1<<n
Varr=V.reshape((2,)*n)   # axis s = site s (file numbering == phi numbering, checked by iso.py)
P1=(1<<61)-1; P2=(1<<62)-57
def job(arg):
    p,al=arg; t=time.time()
    r=tv_mod(n,order,Varr,p,fixA=dict(zip(A,al)))
    return p,al,r.reshape(-1).copy(),time.time()-t
if __name__=='__main__':
    jobs=[(p,al) for p in (P1,P2) for al in itertools.product((0,1),repeat=nA)]
    if os.environ.get('ONE'): jobs=jobs[:1]
    acc={P1:np.zeros(1<<n,dtype=object),P2:np.zeros(1<<n,dtype=object)}
    with Pool(int(os.environ.get('NP','4'))) as pool:
        for p,al,r,dt in pool.imap_unordered(job,jobs):
            acc[p]=acc[p]+r.astype(object); print('done',p==P1,al,round(dt,1),flush=True)
    r1=np.array([int(x)%P1 for x in acc[P1]],dtype=object); r2=np.array([int(x)%P2 for x in acc[P2]],dtype=object)
    np.save(out+'.r1.npy',r1); np.save(out+'.r2.npy',r2)
