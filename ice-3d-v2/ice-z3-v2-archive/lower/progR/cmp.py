import numpy as np, subprocess, sys
rng=np.random.default_rng(1)
for (R,C,vp) in [(1,1,0),(2,1,0),(2,2,0),(3,2,0),(2,3,0),(3,1,1),(3,2,1),(4,2,1),(4,1,1)]:
    T=np.load(f"T_{R}_{C}_{vp}.npy"); n=R*C
    v=rng.integers(0,1000,2**n).astype(float)
    out=subprocess.run(["./layer",str(R),str(C),str(vp),"0"],input="\n".join(map(str,v)),capture_output=True,text=True).stdout.split()
    w=np.array(list(map(float,out)))
    print(R,C,vp,"maxdiff",np.max(np.abs(w-T@v)))
