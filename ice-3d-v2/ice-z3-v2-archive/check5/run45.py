import numpy as np, sys, subprocess, time
from fractions import Fraction
m,k=4,5; n=m*k
VD='/home/user/math-lab/problems/ice-3d/check4/vectors45'
def states(p):
    x=np.arange(1<<n,dtype=np.int64)
    pc=np.zeros_like(x)
    for s in range(n): pc+=(x>>s)&1
    return x[pc==p]          # increasing order = colex order
def run(p,K=None):
    v=np.fromfile(f'{VD}/v_p{p}.bin',dtype='<f8')
    st=states(p); assert len(st)==len(v)
    assert np.all(v>0)
    # exact scaling
    e=np.frexp(v)[1]          # v = f*2^e, f in [0.5,1)
    K=53-int(e.min())         # v*2^K integer for all entries
    wi=[Fraction(float(x))*(1<<K) for x in v]
    assert all(f.denominator==1 for f in wi)
    wi=[int(f) for f in wi]
    assert max(wi).bit_length()+2*n<=127
    full=np.zeros(1<<n,dtype=np.uint64); full[st]=np.array(wi,dtype=np.uint64)
    full.tofile(f'w45_p{p}.bin')
    t=time.time()
    subprocess.run(['./rtw','4','5',f'w45_p{p}.bin',f'tw45_p{p}.bin'],check=True,capture_output=True,env={'OMP_NUM_THREADS':'3'})
    t=time.time()-t
    raw=np.fromfile(f'tw45_p{p}.bin',dtype='<u8').reshape(-1,2)
    # off-sector entries must vanish (block structure)
    off=np.ones(1<<n,bool); off[st]=False
    assert not raw[off].any(), 'nonzero off-sector'
    tw=[int(lo)+(int(hi)<<64) for lo,hi in raw[st]]
    bn,bd=0,1; ln,ld=None,None
    for a in range(len(st)):
        if tw[a]*bd>bn*wi[a]: bn,bd=tw[a],wi[a]
        if ln is None or tw[a]*ld<ln*wi[a]: ln,ld=tw[a],wi[a]
    mx=Fraction(bn,bd); mn=Fraction(ln,ld)
    print(f'p={p} K={K} time={t:.1f}s max={mx} ~{float(mx):.10f} min~{float(mn):.10f} rel_gap={float(mx/mn-1):.3e}',flush=True)
    return mx
if __name__=='__main__':
    res={}
    for p in map(int,sys.argv[1:]):
        res[p]=run(p)
    with open('results45.txt','a') as f:
        for p,x in res.items(): f.write(f'{p} {x.numerator}/{x.denominator}\n')
