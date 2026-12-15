import sys, subprocess, os, re
def plan_to_graph(pf, gf):
    L=open(pf).read().split('\n')
    n,m=map(int,L[2].split()); E=L[3:3+m]
    with open(gf,'w') as f:
        f.write(f"{n} 6 {m}\n"); f.write("\n".join(E)+"\n")
    return n
def run(tag, iters, keep=True):
    n=plan_to_graph(f'plans/{tag}.txt', f'plans/{tag}.g')
    vf=f'vecs/{tag}.bin'; os.makedirs('vecs',exist_ok=True)
    env=dict(os.environ, CAP=str(int(sys.argv[3]) if len(sys.argv)>3 else 1<<29))
    out=subprocess.run(['./ice_tm',f'plans/{tag}.g',str(iters),vf],capture_output=True,text=True,env=env)
    lines=[l for l in out.stdout.splitlines() if l.startswith('it ')]
    if not lines: return None, out.stderr[-300:]
    m=re.search(r'\[(\S+), (\S+)\]',lines[-1]); lo,hi=float(m.group(1)),float(m.group(2))
    return (lo**(1/n), hi**(1/n)), lines[-1]
if __name__=="__main__":
    iters=int(sys.argv[2])
    for tag in open(sys.argv[1]).read().split():
        r,info=run(tag,iters)
        print(tag, "W in [%.7f, %.7f]"%r if r else "FAIL "+info, flush=True)
