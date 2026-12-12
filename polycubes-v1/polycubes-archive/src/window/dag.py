"""Exact recursion of the window grammar as a layered DAG, and its growth rate by fixed-point iteration (floats).
Pairs p = (state, C).  T[p] = V[p,0,ctx0];  V[p,j,ctx] = sum_{Cj subset S_j(ctx)} x*T[(st_j(ctx), Cj)] * V[p,j+1,ctx'].
Usage: python3 dag.py d [kind]"""
import sys, time, math, pickle
import numpy as np
from window import Geo, root_state, children, bits
from rate import subsets

def build(d, kind='A', verbose=True):
    G = Geo(d, kind)
    r = root_state(G)
    pid = {}; plist = []
    def pair(st, C):
        k = (st, C)
        if k not in pid: pid[k] = len(plist); plist.append(k)
        return pid[k]
    dpid = {}; dplist = []     # dp node: (p, j, ctxkey)
    terms = []                 # (layer j, dpnode, child pair, next dpnode or -1)
    pair_root = {}
    todo_states = [r]; done_states = set()
    t0 = time.time()
    while todo_states:
        st = todo_states.pop()
        if st in done_states: continue
        done_states.add(st)
        S, ex = st
        for C in subsets(S):
            p = pair(st, C)
            nc = C.bit_count()
            if nc == 0:
                pair_root[p] = -1; continue
            # contexts: prefix tuple of Csets, merged by effect on later children
            def key_of(pre, j):
                full = list(pre) + [0]*(nc-len(pre))
                kids = children(G, st, C, full)
                return tuple(kids[jj] for jj in range(j, nc)), kids
            layer = {(): None}
            nodes_j = []
            for j in range(nc):
                merged = {}
                for pre in layer:
                    k, kids = key_of(pre, j)
                    merged.setdefault(k, (pre, kids))
                nodes_j.append(merged)
                if j+1 < nc:
                    nxt = {}
                    for k, (pre, kids) in merged.items():
                        Sj, exj = kids[j]
                        for Cj in subsets(Sj): nxt[pre+(Cj,)] = None
                    layer = nxt
            # register dp nodes and terms
            for j in range(nc):
                for k, (pre, kids) in nodes_j[j].items():
                    dk = (p, j, k)
                    if dk not in dpid: dpid[dk] = len(dplist); dplist.append(dk)
            for j in range(nc):
                for k, (pre, kids) in nodes_j[j].items():
                    me = dpid[(p, j, k)]
                    Sj, exj = kids[j]
                    if exj is not None and (Sj, exj) not in done_states: todo_states.append((Sj, exj))
                    for Cj in subsets(Sj):
                        q = pair((Sj, exj), Cj)
                        if j+1 < nc:
                            k2, _ = key_of(pre+(Cj,), j+1)
                            nx = dpid[(p, j+1, k2)]
                        else:
                            nx = -1
                        terms.append((j, me, q, nx))
            pair_root[p] = dpid[(p, 0, nodes_j[0] and next(iter(nodes_j[0])))]
    if verbose:
        print(f"d={d} kind={kind}: states={len(done_states)} pairs={len(plist)} dpnodes={len(dplist)} terms={len(terms)} build {time.time()-t0:.1f}s", flush=True)
    return dict(G=G, plist=plist, dplist=dplist, terms=terms, pair_root=pair_root, root=r)

def arrays(B):
    terms = np.array(B['terms'], dtype=np.int64)
    layers = []
    for j in sorted(set(terms[:,0].tolist()), reverse=True):
        t = terms[terms[:,0]==j]
        layers.append((t[:,1], t[:,2], t[:,3]))
    pr = np.array([B['pair_root'][p] for p in range(len(B['plist']))], dtype=np.int64)
    return layers, pr

def iterate(x, layers, pr, NP, ND, itmax=20000, tol=1e-13, T0=None):
    T = np.zeros(NP) if T0 is None else T0.copy()
    for it in range(itmax):
        V = np.zeros(ND+1); V[ND] = 1.0     # index ND = terminal (nx=-1)
        for me, q, nx in layers:
            nxi = np.where(nx < 0, ND, nx)
            np.add.at(V, me, x*T[q]*V[nxi])
        Tn = np.where(pr < 0, 1.0, V[np.where(pr < 0, ND, pr)])
        if not np.all(np.isfinite(Tn)) or Tn.max() > 1e8: return None, it
        if np.max(np.abs(Tn-T)) <= tol*Tn.max(): return Tn, it
        T = Tn
    return T, itmax

def rate(B, iters=40):
    layers, pr = arrays(B)
    NP = len(B['plist']); ND = len(B['dplist'])
    d = B['G'].d
    lo, hi = 0.0, 1.0/((2*d-3)*math.e)
    while iterate(hi, layers, pr, NP, ND, itmax=3000)[0] is not None: hi *= 1.1
    for _ in range(iters):
        m = (lo+hi)/2
        T, it = iterate(m, layers, pr, NP, ND, itmax=4000)
        if T is not None and it < 4000: lo = m
        else: hi = m
    return lo, hi

if __name__ == '__main__':
    d = int(sys.argv[1]); kind = sys.argv[2] if len(sys.argv) > 2 else 'A'
    t = time.time()
    B = build(d, kind)
    lo, hi = rate(B, iters=int(sys.argv[3]) if len(sys.argv) > 3 else 30)
    lam = 1/lo
    print(f"d={d} window-grammar growth rate in [{1/hi:.5f}, {1/lo:.5f}]  K ~ {(lam-(2*d-3)*math.e)*2*d/math.e:.4f}  ({time.time()-t:.1f}s)")
