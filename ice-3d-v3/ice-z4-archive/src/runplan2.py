import sys, subprocess, os, re
def plan_to_graph(pf, gf):
    L=open(pf).read().split('\n')
    n,m=map(int,L[2].split()); E=L[3:3+m]; rest=[l for l in L[3+m:] if l.strip()]
    with open(gf,'w') as f:
        f.write(f"{n} 6 {m}\n"); f.write("\n".join(E)+"\n")
        for l in rest: f.write(l.strip()+"\n")
    return n
def run(tag, iters):
    n=plan_to_graph(f'plans/{tag}.txt', f'plans/{tag}.g2')
    vf=f'vecs/{tag}.bin'
    env=dict(os.environ, CAP=os.environ.get('CAP',str(1<<29)))
    p=subprocess.Popen(['./ice_tm2',f'plans/{tag}.g2',str(iters),vf],stdout=subprocess.PIPE,text=True,env=env)
    last=None
    with open(f'logs/{tag}.log','w') as lg:
        for l in p.stdout:
            lg.write(l); lg.flush()
            if l.startswith('it '): last=l
    p.wait()
    if not last: return None,'fail'
    m=re.search(r'\[(\S+), (\S+)\]',last); lo,hi=float(m.group(1)),float(m.group(2))
    return (lo**(1/n), hi**(1/n)), last
if __name__=="__main__":
    os.makedirs('logs',exist_ok=True)
    iters=int(sys.argv[2])
    for tag in sys.argv[1].split(','):
        r,info=run(tag,iters)
        print(tag, "W in [%.7f, %.7f]"%r if r else "FAIL "+info, flush=True)
