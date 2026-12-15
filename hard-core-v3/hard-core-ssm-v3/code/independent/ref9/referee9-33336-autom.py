#!/usr/bin/env python3
"""referee9 (2026-12-05): own free-walk enumeration and own suffix automaton for 3^4.6, written from the
TRUE geometry (triangular lattice i*a+j*b minus the perfect code i+3j = 0 mod 7; true ccw rotation),
without reading arch_free's automaton code paths.  Rule = rank string RS on positions 1..4 counted ccw
from the back edge; walk dies at v_j if some v_i (1 <= i <= j-2) is adjacent to v_j and
rank_i(exit v_{i+1}) < rank_i(v_j).  T^+(v): no kills at i = 0.
Automaton (paper Sec. 5/6 spec): state = stored suffix up to translation, translation orbit = (i+3j) mod 7;
step rejected if it lands on a stored vertex or a kill at a stored u_t with u_{t-1},u_t,u_{t+1} stored;
then drop oldest while (#stored steps) + dist(oldest, new) > K (graph distance).
Usage: autom.py brute RS N [classes]     counts c_n, n = 0..N from each class
       autom.py autom RS K N [P1,..,P4]  automaton stats, Perron root, counts a_n vs brute to N,
                                         optional weighted Perron root of diag(P_deg/2^40) M'"""
import sys, math
from collections import deque
import numpy as np
HAND = 3
TRI = [(1,0),(0,1),(-1,1),(-1,0),(0,-1),(1,-1)]
def kept(v): return (v[0] + HAND*v[1]) % 7 != 0
def cls(v): return (v[0] + HAND*v[1]) % 7          # translation orbit, 1..6
def nbrs(v): return [(v[0]+a, v[1]+b) for (a, b) in TRI if kept((v[0]+a, v[1]+b))]   # true ccw order
REP = {}
for i in range(-3, 4):
    for j in range(-3, 4):
        if kept((i, j)) and cls((i, j)) not in REP: REP[cls((i, j))] = (i, j)
CLASSES = sorted(REP)

def make_rank(RS):
    R = [None] + [int(ch) for ch in RS]
    def rank(prev, cur, nxt):
        ns = nbrs(cur); b = ns.index(prev); k = ns.index(nxt)
        p = (k - b) % len(ns); assert p != 0
        return R[p]
    return rank

def brute(RS, N, start):
    rank = make_rank(RS)
    cnt = [0]*(N+1)
    walk = [start]; idx = {start: 0}
    def rec(n):
        cnt[n] += 1
        if n == N: return
        cur = walk[n]
        for X in nbrs(cur):
            if X in idx: continue
            bad = False
            for Y in nbrs(X):
                i = idx.get(Y)
                if i is None or i < 1 or i > n-1: continue
                if rank(walk[i-1], walk[i], walk[i+1]) < rank(walk[i-1], walk[i], X): bad = True; break
            if bad: continue
            walk.append(X); idx[X] = n+1
            rec(n+1)
            walk.pop(); del idx[X]
    rec(0)
    return cnt

def bfs_dist(K):
    D = {}
    for c, r in REP.items():
        d = {r: 0}; Q = deque([r])
        while Q:
            v = Q.popleft()
            if d[v] >= K: continue
            for u in nbrs(v):
                if u not in d: d[u] = d[v]+1; Q.append(u)
        D[c] = {(u[0]-r[0], u[1]-r[1]): dd for u, dd in d.items()}
    return D

def automaton(RS, K):
    rank = make_rank(RS); D = bfs_dist(K)
    def dist(a, b):   # graph distance, exact if <= K, else K+1
        return D[cls(a)].get((b[0]-a[0], b[1]-a[1]), K+1)
    def key(suf):
        o = suf[0]
        return (cls(o),) + tuple((u[0]-o[0], u[1]-o[1]) for u in suf[1:])
    ids = {}; sufs = []
    for c in CLASSES:
        ids[(c,)] = len(sufs); sufs.append([REP[c]])
    nroot = len(sufs)
    src = []; dstl = []
    q = 0
    while q < len(sufs):
        suf = sufs[q]; L = len(suf) - 1; cur = suf[-1]
        for X in nbrs(cur):
            if X in suf: continue
            bad = False
            for t in range(1, L):          # u_{t-1}, u_t, u_{t+1} stored, t+1 <= L, so i <= j-2
                if X in nbrs(suf[t]) and rank(suf[t-1], suf[t], suf[t+1]) < rank(suf[t-1], suf[t], X):
                    bad = True; break
            if bad: continue
            new = suf + [X]
            while (len(new)-1) + dist(new[0], X) > K: new = new[1:]
            assert len(new) >= 2
            k = key(new)
            if k not in ids:
                o = new[0]; r = REP[cls(o)]; sh = (r[0]-o[0], r[1]-o[1])
                ids[k] = len(sufs); sufs.append([(u[0]+sh[0], u[1]+sh[1]) for u in new])
            src.append(q); dstl.append(ids[k])
        q += 1
    return nroot, len(sufs), np.array(src, dtype=np.int64), np.array(dstl, dtype=np.int64)

def perron(nroot, ns, src, dst, iters=20000, tol=1e-13, wt=None):
    m = src >= nroot
    s, d = src[m] - nroot, dst[m] - nroot
    n = ns - nroot
    x = np.ones(n); lo = hi = None
    for it in range(iters):
        y = np.bincount(s, weights=x[d], minlength=n)
        if wt is not None: y = y*wt
        y2 = y + 0.5*x
        r = y2[x > 0]/x[x > 0]
        lo, hi = r.min()-0.5, r.max()-0.5
        x = y2/np.max(y2)
        if hi - lo < tol*hi: break
    return lo, hi, it

if __name__ == '__main__':
    mode, RS = sys.argv[1], sys.argv[2]
    if mode == 'brute':
        N = int(sys.argv[3])
        cl = [int(c) for c in sys.argv[4].split(',')] if len(sys.argv) > 4 else CLASSES
        for c in cl:
            print('brute RS=%s true class %d (rep %s) n=0..%d: %s' % (RS, c, REP[c], N, ' '.join(map(str, brute(RS, N, REP[c])))))
            sys.stdout.flush()
    else:
        K, N = int(sys.argv[3]), int(sys.argv[4])
        nroot, ns, src, dst = automaton(RS, K)
        deg = np.bincount(src, minlength=ns)
        hist = np.bincount(deg, minlength=6)
        into_root = int(np.sum(dst < nroot)); maxnr = int(deg[nroot:].max())
        print('autom RS=%s K=%d: states=%d (roots %d) edges=%d edge-into-root=%d max-nonroot-deg=%d deg-hist: %s' % (
            RS, K, ns, nroot, len(src), into_root, maxnr, ' '.join(map(str, hist))))
        lo, hi, it = perron(nroot, ns, src, dst)
        print('  Perron(M\') float bracket [%.12f, %.12f] its=%d' % (lo, hi, it))
        if len(sys.argv) > 5:   # weighted Perron root with per-node factors P_d/2^40, d = 1..4
            Pd = [0.0] + [int(v)/2.0**40 for v in sys.argv[5].split(',')]
            wt = np.array([Pd[k] for k in deg[nroot:]])
            lo, hi, it = perron(nroot, ns, src, dst, wt=wt)
            print('  weighted Perron float bracket [%.12f, %.12f] its=%d' % (lo, hi, it))
        if N > 0:
            a = np.zeros(ns); a[0] = 1   # root of first class
            seq = []
            for n in range(N+1):
                seq.append(int(round(a.sum())))
                a = np.bincount(dst, weights=a[src], minlength=ns)
            bc = brute(RS, N, REP[CLASSES[0]])
            print('  a_n (automaton) :', ' '.join(map(str, seq)))
            print('  c_n (own brute) :', ' '.join(map(str, bc)))
            print('  a_n >= c_n all n: %s; equal up to n = %d' % (all(x >= y for x, y in zip(seq, bc)),
                  max([n for n in range(N+1) if all(seq[m] == bc[m] for m in range(n+1))])))
