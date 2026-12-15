import sys, subprocess, os, re, math
import gen
def run(B, iters, vf=None, keep=False):
    n,D,E=gen.make([list(r) for r in B])
    tag="_".join(str(x) for r in B for x in r)
    fn=f'/tmp/g_{tag}.g'
    with open(fn,'w') as f:
        f.write(f"{n} {D} {len(E)}\n"); f.writelines(f"{u} {v}\n" for u,v in E)
    vf=vf or f'/tmp/v_{tag}.bin'
    if not keep and os.path.exists(vf): os.remove(vf)
    env=dict(os.environ, CAP=str(1<<29))
    out=subprocess.run(['./ice_tm',fn,str(iters),vf],capture_output=True,text=True,env=env)
    lines=[l for l in out.stdout.splitlines() if l.startswith('it ')]
    if not lines: return None
    m=re.search(r'\[(\S+), (\S+)\]',lines[-1])
    lo,hi=float(m.group(1)),float(m.group(2))
    return lo**(1/n), hi**(1/n)
if __name__=="__main__":
    planfile=sys.argv[1]; iters=int(sys.argv[2]); maxpk=float(sys.argv[3])
    for line in open(planfile):
        t=line.split(); n=int(t[0]); pk=float(t[2])
        if pk>maxpk: continue
        B=eval(line.split(" use ")[1])
        r=run(B,iters)
        print(n, "W in [%.7f, %.7f]"%r if r else "FAIL", "pk %.1f"%pk, line.split(" class ")[1].strip(), flush=True)
