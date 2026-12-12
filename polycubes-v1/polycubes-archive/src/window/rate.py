"""Growth rate of the window grammar (floats; heuristic numbers only).  Pairs (state, C) are the types;
T(state,C) = sum over child sets of the children of prod_j x*T(child_j, C_j).
Usage: python3 rate.py d [kind]"""
import sys, math, time
import numpy as np
from window import Geo, root_state, children, bits

def subsets(m):
    s = m
    while True:
        yield s
        if s == 0: break
        s = (s-1) & m

def build(d, kind='A', maxpairs=10**7):
    G = Geo(d, kind)
    pid = {}; plist = []; terms = []
    def pair(st, C):
        k = (st, C)
        if k not in pid:
            pid[k] = len(plist); plist.append(k); terms.append(None)
        return pid[k]
    r = root_state(G)
    stack = [pair(r, C) for C in subsets(r[0])]
    seen_states = {}
    while stack:
        p = stack.pop()
        if terms[p] is not None: continue
        st, C = plist[p]
        nc = C.bit_count()
        tl = []
        if nc == 0:
            terms[p] = tl; continue
        # enumerate child-set tuples sequentially
        def rec(j, Csets, acc):
            if j == nc:
                tl.append(tuple(acc)); return
            kids = children(G, st, C, Csets + [0]*(nc-len(Csets)))
            Sj, exj = kids[j]
            for Cj in subsets(Sj):
                q = pair((Sj, exj), Cj)
                if terms[q] is None: stack.append(q)
                rec(j+1, Csets+[Cj], acc+[q])
        rec(0, [], [])
        terms[p] = tl
        if len(plist) > maxpairs: raise RuntimeError("too many pairs")
    return G, plist, terms

def arrays(terms):
    by = {}
    for p, tl in enumerate(terms):
        for t in tl:
            o, rows = by.setdefault(len(t), ([], []))
            o.append(p); rows.append(t)
    return {j: (np.array(o), np.array(r)) for j, (o, r) in by.items()}

def converges(x, bs, N, itmax=100000):
    T = np.zeros(N)
    for it in range(itmax):
        Tn = np.ones(N)
        for j, (o, r) in bs.items():
            Tn[o] = 0.0
        for j, (o, r) in bs.items():
            np.add.at(Tn, o, np.prod(x*T[r], axis=1))
        if not np.all(np.isfinite(Tn)) or Tn.max() > 1e6: return False
        if np.max(np.abs(Tn-T)) < 1e-12*max(1, Tn.max()): return True
        T = Tn
    return True

if __name__ == '__main__':
    d = int(sys.argv[1]); kind = sys.argv[2] if len(sys.argv) > 2 else 'A'
    t0 = time.time()
    G, plist, terms = build(d, kind)
    nterm = sum(len(t) for t in terms)
    print(f"d={d} kind={kind} pairs={len(plist)} states={len(set(s for s,_ in plist))} terms={nterm} build {time.time()-t0:.1f}s", flush=True)
    bs = arrays(terms); N = len(plist)
    lo, hi = 0.0, 1.0/(2*d-3)/math.e*1.2
    for _ in range(30):
        m = (lo+hi)/2
        if converges(m, bs, N): lo = m
        else: hi = m
    lam = 1/lo
    print(f"d={d} window-grammar growth rate ~ {lam:.5f}  K ~ {(lam-(2*d-3)*math.e)*2*d/math.e:.4f}  ({time.time()-t0:.1f}s)")
