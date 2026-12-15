import sys, subprocess, os, re
sys.path.insert(0,'.')
from lat import hnf_list, minl1
import gen
def run(B, iters, tag):
    n,D,E=gen.make([list(r) for r in B])
    fn=f'/tmp/sc_{tag}.g'
    with open(fn,'w') as f:
        f.write(f"{n} {D} {len(E)}\n"); f.writelines(f"{u} {v}\n" for u,v in E)
    vf=f'/tmp/sc_{tag}.bin'
    if os.path.exists(vf): os.remove(vf)
    out=subprocess.run(['./ice_tm',fn,str(iters),vf],capture_output=True,text=True).stdout
    lines=[l for l in out.splitlines() if l.startswith('it ')]
    m=re.search(r'\[(\S+), (\S+)\]\s+W<=(\S+)',lines[-1]); peak=int(lines[-1].split()[3])
    lo,hi=float(m.group(1)),float(m.group(2))
    return lo**(1/n), hi**(1/n), peak
lo,hi=int(sys.argv[1]),int(sys.argv[2]); iters=int(sys.argv[3]) if len(sys.argv)>3 else 60
for n in range(lo,hi+1):
    res=[]
    for B in hnf_list(n):
        if minl1(B)<3: continue
        a,b,pk=run(B,iters,'x')
        res.append((b,a,pk,B))
    res.sort()
    for r in res[:4]: print(n, "W in [%.6f, %.6f]"%(r[1],r[0]), "peak",r[2], r[3], flush=True)
    print(n,"worst %.6f"%res[-1][0], "count",len(res),flush=True)
