# Growth rate of the radius-2 grammar itself (not the geometric ansatz): smallest fixed point of T = x*Phi(T) over the
# reachable node types (e, S) of src/checker/fast.py; critical x by bisection.  Floats, about 3 digits: heuristic only.
# Usage: python3 grammar_rate.py 2 3 4
import sys, math, numpy as np
import os; sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), 'checker'))
from fast import reachable, slot
def build(d, kind='A'):
    states, g = reachable(d, kind)
    L, n, neg, perpm = g
    states = sorted(states); idx = {st:i for i,st in enumerate(states)}
    bysize = {}   # j -> (owner list, child index rows)
    for si,(e,S) in enumerate(states):
        Sl=[i for i in range(n) if S>>i&1]; k=len(Sl)
        for m in range(1,1<<k):
            E=0; row=[]
            for i in range(k):
                if m>>i&1:
                    c=Sl[i]; row.append(idx[(c,slot(n,neg,perpm,c,e,E))]); E|=1<<c
            o,r=bysize.setdefault(len(row),([],[]))
            o.append(si); r.append(row)
    bs={j:(np.array(o),np.array(r)) for j,(o,r) in bysize.items()}
    # root: all 2d slots, children straight (f=None)
    return states, bs, len(states)
def converges(x, bs, N, itmax=200000):
    T=np.zeros(N)
    for it in range(itmax):
        Tn=np.ones(N)
        for j,(o,r) in bs.items():
            np.add.at(Tn,o,np.prod(T[r],axis=1))
        Tn*=x
        if not np.all(np.isfinite(Tn)) or Tn.max()>50: return False
        if np.max(np.abs(Tn-T))<1e-13: return True
        T=Tn
    return True
for d in [int(a) for a in sys.argv[1:]]:
    states,bs,N=build(d)
    lo,hi=0.0,1.0
    for _ in range(22):
        mid=(lo+hi)/2
        if converges(mid,bs,N): lo=mid
        else: hi=mid
    lam=1/lo
    print("d",d,"states",N,"grammar growth rate ~",round(lam,4),"K_gram ~",round((lam-(2*d-3)*math.e)*2*d/math.e,4),flush=True)
