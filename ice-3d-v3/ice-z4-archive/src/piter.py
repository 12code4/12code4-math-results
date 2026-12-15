# Power iteration with program B's kernel (mod 2^64 = exact while TV < 2^64).
# Vector entries are integers in [1, 2^S]; damped step per popcount sector.
# Usage: piter.py TAG ITERS [S]   -> vecs/TAG.bin (float, per-sector max 1)
import sys, os, subprocess, numpy as np, time
tag=sys.argv[1]; iters=int(sys.argv[2]); polish=int(sys.argv[3]) if len(sys.argv)>3 else 2
S=8; hiest=None; DAMP=float(os.environ.get("DAMP","1"))
plan=f'plans/{tag}.txt'; n=int(open(plan).read().split('\n')[2].split()[0]); N=1<<n
pc=np.zeros(N,dtype=np.int8)
for k in range(n): pc+=((np.arange(N,dtype=np.int64)>>k)&1).astype(np.int8)
vf=f'vecs/{tag}.bin'
v=np.fromfile(vf) if os.path.exists(vf) else np.ones(N)
def toint(v):
    w=np.empty(N)
    for p in range(n+1):
        m=pc==p; w[m]=v[m]/v[m].max()
    return np.maximum(1,np.rint(w*2.0**S)).astype(np.uint64)
os.makedirs('pit',exist_ok=True)
PB='../math-lab/problems/ice-4d/check/progB/progB'
for it in range(iters+polish):
    exact2 = it>=iters
    if exact2: S=40
    elif hiest: S=max(8,min(40,int(61-np.log2(hiest*1.5))))
    V=toint(v); V.astype('<u8').tofile(f'pit/{tag}.V')
    t=time.time()
    if exact2:
        r=subprocess.run([PB,plan,f'pit/{tag}.V',f'pit/{tag}.raw','--dump',f'pit/{tag}.TV','--threads',os.environ.get('NT','3')],capture_output=True,text=True)
        if r.returncode: print(r.stderr); sys.exit(1)
        w3=np.fromfile(f'pit/{tag}.TV',dtype='<u8').reshape(-1,3).astype(np.float64)
        TV=w3[:,0]+2.0**64*(w3[:,1]+2.0**64*w3[:,2])
    else:
        r=subprocess.run(['./progBi',plan,f'pit/{tag}.V',f'pit/{tag}.raw','--dump',f'pit/{tag}.TV','--threads',os.environ.get('NT','3')],env=dict(os.environ,PROGB_ITER='1'),capture_output=True,text=True)
        if r.returncode: print(r.stderr); sys.exit(1)
        TV=np.fromfile(f'pit/{tag}.TV',dtype='<u8').astype(np.float64)
        assert TV.max() < 2.0**63, "TV may have wrapped mod 2^64"
    Vf=V.astype(np.float64)
    R=TV/Vf; lo=np.zeros(n+1); hi=np.zeros(n+1); new=np.empty(N)
    for p in range(n+1):
        m=pc==p; lo[p]=R[m].min(); hi[p]=R[m].max()
        new[m]=TV[m]+DAMP*0.5*(lo[p]+hi[p])*Vf[m]
    bp=int(np.argmax(hi)); v=new; hiest=hi.max()
    print(f"it {it+1} S={S} {'exact2' if exact2 else 'fast'} {time.time()-t:.1f}s best p={bp} [{lo[bp]:.15g}, {hi[bp]:.15g}] W<={hi[bp]**(1/n):.10f} max_over_p_hi^(1/n)={hi.max()**(1/n):.10f}",flush=True)
w=np.empty(N)
for p in range(n+1):
    m=pc==p; w[m]=v[m]/v[m].max()
w.tofile(vf)
