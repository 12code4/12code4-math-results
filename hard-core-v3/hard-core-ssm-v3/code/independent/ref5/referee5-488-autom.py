#!/usr/bin/env python3
"""referee5-488-autom.py -- referee 5 (2026-12-05): my own suffix automaton for the 4.8^2 free-walk trees, on the
true-geometry lattice of referee5-488-geo.py (not the .lat file), to compare sizes and Perron roots with arch_free at
small memory K.

State: stored suffix u_0..u_L of the walk, up to translation (key = type of u_0 and the displacements of u_1..u_L
relative to u_0's cell).  Root = single start vertex, one per type.  Step to x: reject if x is stored, or if a stored
u_t with 1 <= t <= L-1 (so u_{t-1}, u_{t+1} stored) is adjacent to x with rank_t(u_{t+1}) < rank_t(x).  Then delete the
oldest stored vertex while (#stored steps) + dist(oldest, x) > K  (draft §6, honeycomb/triangular sentence).

Usage: referee5-488-autom.py RS K [lam_num lam_den P1 P2]
  prints states, transitions, degree histogram, unweighted Perron root (power iteration, float);
  with P's also the weighted Perron root of diag(P_deg/2^40) M' (float).
"""
import sys, importlib.util, os
from collections import deque
here = os.path.dirname(os.path.abspath(__file__))
spec = importlib.util.spec_from_file_location("geo", os.path.join(here, "referee5-488-geo.py"))
geo = importlib.util.module_from_spec(spec); spec.loader.exec_module(geo)

def main():
    rs = sys.argv[1]; K = int(sys.argv[2])
    rank = {p + 1: int(ch) for p, ch in enumerate(rs)}
    rotc = {t: geo.ccw((0, 0, t)) for t in geo.TYPES}
    def rot(v): return [(u[0] + v[0], u[1] + v[1], u[2]) for u in rotc[v[2]]]
    def rk(prev, cur, x):
        o = rot(cur); p = (o.index(x) - o.index(prev)) % 3
        assert p in (1, 2); return rank[p]
    # graph distance by BFS (cached per (type, displacement))
    dcache = {}
    def dist(a, b):
        key = (a[2], b[0] - a[0], b[1] - a[1], b[2])
        if key in dcache: return dcache[key]
        src = (0, 0, a[2]); tgt = (key[1], key[2], key[3])
        # BFS with cutoff K+1
        seen = {src: 0}; dq = deque([src]); res = K + 1
        while dq:
            v = dq.popleft(); dv = seen[v]
            if v == tgt: res = dv; break
            if dv >= K + 1: continue
            for u in geo.nbrs(v):
                if u not in seen: seen[u] = dv + 1; dq.append(u)
        res = min(res, K + 1)            # exact if <= K, else "> K"
        dcache[key] = res
        return res
    def norm(st):
        a, b, _ = st[0]
        return tuple((x - a, y - b, t) for x, y, t in st)
    roots = [((0, 0, t),) for t in geo.TYPES]
    idx = {}; states = []; trans = []
    for r in roots: idx[r] = len(states); states.append(r)
    q = 0
    while q < len(states):
        st = states[q]; L = len(st) - 1; cur = st[L]; out = []
        for x in geo.nbrs(cur):
            if x in st: continue
            dead = False
            for t in range(1, L):
                if x in geo.nbrs(st[t]) and rk(st[t - 1], st[t], st[t + 1]) < rk(st[t - 1], st[t], x):
                    dead = True; break
            if dead: continue
            ns = list(st) + [x]
            while (len(ns) - 1) + dist(ns[0], x) > K: ns.pop(0)
            assert len(ns) >= 2
            key = norm(ns)
            if key not in idx: idx[key] = len(states); states.append(key)
            out.append(idx[key])
        trans.append(out); q += 1
    NS = len(states); NE = sum(len(o) for o in trans)
    hist = [0, 0, 0, 0]
    for o in trans: hist[len(o)] += 1
    into_root = any(d < 4 for o in trans for d in o)
    nonroot_max = max(len(o) for o in trans[4:])
    print("myautom R=%s K=%d: states=%d edges=%d deg-hist %s edge-into-root=%s max-nonroot-deg=%d" %
          (rs, K, NS, NE, " ".join(map(str, hist)), into_root, nonroot_max))
    def perron(w):
        v = [1.0] * NS; lam = 0
        for it in range(20000):
            nv = [0.0] * NS
            for i in range(4, NS):
                s = 0.0
                for d in trans[i]: s += v[d]
                nv[i] = w[len(trans[i])] * s + 0.5 * v[i]   # shift for aperiodicity
            m = max(nv); nv = [a / m for a in nv]
            if it % 50 == 49:
                rat = [ (w[len(trans[i])] * sum(nv[d] for d in trans[i]) + 0.5 * nv[i]) / nv[i] for i in range(4, NS) if nv[i] > 1e-250]
                lo, hi = min(rat) - 0.5, max(rat) - 0.5
                if hi - lo < 1e-11: return lo, hi
            v = nv
        return lo, hi
    lo, hi = perron([0, 1, 1, 1])
    print("  unweighted Perron(M') in [%.12f, %.12f]" % (lo, hi))
    if len(sys.argv) > 3:
        P1, P2 = int(sys.argv[5]), int(sys.argv[6])
        lo, hi = perron([0, P1 / 2 ** 40, P2 / 2 ** 40, 0])
        print("  weighted Perron diag(P/2^40)M' in [%.12f, %.12f]" % (lo, hi))

main()
