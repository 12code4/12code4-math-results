# local search over rank orders (insertion moves), blocks: turn (2d items: S fixed top + F2..Bd,U) and straight (F2..Bd,O; P=0)
import subprocess, sys, os, re
from multiprocessing import Pool
D=int(sys.argv[1]); K=int(sys.argv[2])
turn=[int(x) for x in sys.argv[3].split()]   # ranks for F2,B2,...,Fd,Bd,U (2d-1 numbers)
strt=[int(x) for x in sys.argv[4].split()]   # ranks for F2,...,Bd,O (2d-1 numbers)
def rs(t,s): return ' '.join(['19']+[str(x) for x in t]+['19']+[str(x) for x in s]+['0'])
cache={}
def growth(r):
    env=dict(os.environ,KILLRD=r,OMP_NUM_THREADS='1')
    out=subprocess.run(['/tmp/pk3d','zd',str(D),str(K)],env=env,capture_output=True,text=True).stdout
    m=re.search(r'= ([0-9.]+) \(rounded up\)',out)
    return float(m.group(1))
def order_to_ranks(order):  # order: list of item indices from lowest to highest -> ranks
    r=[0]*len(order)
    for pos,it in enumerate(order): r[it]=pos
    return r
def ranks_to_order(r): return sorted(range(len(r)),key=lambda i:r[i])
def neigh(order):
    n=len(order); out=set()
    for i in range(n):
        for j in range(n):
            if i==j: continue
            o=order[:]; x=o.pop(i); o.insert(j,x); out.add(tuple(o))
    return [list(o) for o in out]
pool=Pool(int(os.environ.get("NP","4")))
def evalmany(rlist):
    todo=[r for r in rlist if r not in cache]
    for r,g in zip(todo,pool.map(growth,todo)): cache[r]=g
    return [cache[r] for r in rlist]
cur_t=ranks_to_order(turn); cur_s=ranks_to_order(strt)
best=evalmany([rs(order_to_ranks(cur_t),order_to_ranks(cur_s))])[0]
print('start',best,rs(order_to_ranks(cur_t),order_to_ranks(cur_s)),flush=True)
improved=True
while improved:
    improved=False
    for blk in ('t','s'):
        while True:
            cands=neigh(cur_t if blk=='t' else cur_s)
            rl=[rs(order_to_ranks(c),order_to_ranks(cur_s)) if blk=='t' else rs(order_to_ranks(cur_t),order_to_ranks(c)) for c in cands]
            gs=evalmany(rl)
            i=min(range(len(gs)),key=lambda k:gs[k])
            if gs[i]<best-1e-12:
                best=gs[i]
                if blk=='t': cur_t=cands[i]
                else: cur_s=cands[i]
                improved=True
                print(blk,best,rl[i],flush=True)
            else: break
print('final',best,rs(order_to_ranks(cur_t),order_to_ranks(cur_s)),flush=True)
