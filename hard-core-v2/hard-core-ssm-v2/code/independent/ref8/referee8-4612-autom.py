#!/usr/bin/env python3
"""referee8 (2026-12-05): independent free-walk enumeration and suffix automaton for 4.6.12,
written from draft.tex Sections 2, 5, 6 only, on the TRUE geometry (no use of the .lat file except
for the class correspondence produced by referee8-4612-geo.py, needed to compare per class).

Vertices (i, j, k): 12-gon vertex k (angle 15 + 30k degrees) of the 12-gon centred at
i*B1 + j*B2, B1 = (3+sqrt3, 0), B2 = (3+sqrt3)(1/2, sqrt3/2).  Neighbours and their ccw order
come from the Euclidean coordinates.

Rule RS (two digits): at v_i (i >= 1) entered from v_{i-1}, the other two edges get positions
1, 2 counter-clockwise starting after the back edge (1 = right turn); rank(pos) = RS[pos-1].
Kill: v_j ~ v_i, 1 <= i <= j-2, rank_i(v_{i+1}) < rank_i(v_j).

Automaton: stored suffix u_0..u_L; step to X rejected if X stored or if a kill by a stored u_t
with 1 <= t <= L-1; then delete the oldest while (stored steps) + dist(oldest, X) > K.
States are suffixes up to translation (normalised so that u_0 lies in cell (0,0)); roots are the
12 one-vertex suffixes.

Usage:  referee8-4612-autom.py brute RS N          counts per true type k, n = 0..N
        referee8-4612-autom.py wperron RS K P1 P2    weighted Perron root (float)
        referee8-4612-autom.py autom RS K [N [BRS]] automaton stats, Perron root, counts vs brute to N
                                                    (BRS: brute-force rule, for a negative control;
                                                     env SAB=1: reversed square-closing kill in the automaton, negative control)
"""
import sys, math, itertools, json
from collections import deque
import numpy as np, os
SAB = int(os.environ.get('SAB', '0'))   # negative control: 1 = reversed kill comparison at t = L-2 (squares) in the automaton only

s3 = math.sqrt(3.0); A = 3 + s3
B1 = (A, 0.0); B2 = (A / 2, A * s3 / 2)
R12 = 1 / (2 * math.sin(math.pi / 12))
VERT = [(R12 * math.cos(math.radians(15 + 30 * k)), R12 * math.sin(math.radians(15 + 30 * k))) for k in range(12)]
def tpos(i, j, k): return (i * B1[0] + j * B2[0] + VERT[k][0], i * B1[1] + j * B2[1] + VERT[k][1])
TNB = {}
for k in range(12):
    p = tpos(0, 0, k); nb = []
    for i, j, k2 in itertools.product(range(-2, 3), range(-2, 3), range(12)):
        if (i, j, k2) == (0, 0, k): continue
        qq = tpos(i, j, k2)
        if abs(math.hypot(qq[0] - p[0], qq[1] - p[1]) - 1) < 1e-9: nb.append((i, j, k2))
    nb.sort(key=lambda t: math.atan2(tpos(*t)[1] - p[1], tpos(*t)[0] - p[0]))
    assert len(nb) == 3
    TNB[k] = nb

def nbrs(v):
    i, j, k = v
    return [(i + a, j + b, c) for (a, b, c) in TNB[k]]

def rank(RS, prev, cur, nxt):
    nb = nbrs(cur); ib = nb.index(prev); pos = (nb.index(nxt) - ib) % 3
    assert pos in (1, 2)
    return int(RS[pos - 1])

def killed(RS, walk, index, X):
    """walk: list of vertices v_0..v_n, index: dict vertex -> position. X = v_{n+1} candidate."""
    j = len(walk)
    for Y in nbrs(X):
        i = index.get(Y)
        if i is None or i < 1 or i > j - 2: continue
        if rank(RS, walk[i - 1], walk[i], walk[i + 1]) < rank(RS, walk[i - 1], walk[i], X): return True
    return False

def brute(RS, N):
    res = {}
    for k in range(12):
        cnt = [0] * (N + 1)
        walk = [(0, 0, k)]; index = {(0, 0, k): 0}
        def rec():
            n = len(walk) - 1; cnt[n] += 1
            if n == N: return
            for X in nbrs(walk[-1]):
                if X in index: continue
                if killed(RS, walk, index, X): continue
                index[X] = len(walk); walk.append(X)
                rec()
                walk.pop(); del index[X]
        sys.setrecursionlimit(10000); rec()
        res[k] = cnt
    return res

# ---------------- distances ----------------
DIST = {}
def build_dist(R):
    for k in range(12):
        d = {(0, 0, k): 0}; dq = deque([(0, 0, k)])
        while dq:
            v = dq.popleft()
            if d[v] >= R: continue
            for w in nbrs(v):
                if w not in d: d[w] = d[v] + 1; dq.append(w)
        DIST[k] = d
def dist(u, v):
    return DIST[u[2]].get((v[0] - u[0], v[1] - u[1], v[2]), 10 ** 9)

def norm(suf):
    i0, j0 = suf[0][0], suf[0][1]
    return tuple((a - i0, b - j0, c) for (a, b, c) in suf)

def step(RS, K, suf, X):
    if X in suf: return None
    L = len(suf) - 1                     # suf = u_0..u_L
    for t in range(1, L):                # 1 <= t <= L-1, needs u_{t-1}, u_t, u_{t+1}
        if X in nbrs(suf[t]):
            r_exit = rank(RS, suf[t - 1], suf[t], suf[t + 1]); r_x = rank(RS, suf[t - 1], suf[t], X)
            if SAB and t == L - 2:           # negative control: reversed comparison for square-closing kills only
                if r_exit > r_x: return None
            elif r_exit < r_x: return None
    new = list(suf) + [X]
    while (len(new) - 1) + dist(new[0], X) > K:
        new.pop(0)
    return norm(new)

def autom(RS, K):
    build_dist(K + 2)
    ids = {}; states = []; trans = []
    for k in range(12):
        ids[((0, 0, k),)] = len(states); states.append(((0, 0, k),))
    qi = 0
    while qi < len(states):
        s = states[qi]; out = []
        for X in nbrs(s[-1]):
            ns = step(RS, K, s, X)
            if ns is None: continue
            if ns not in ids: ids[ns] = len(states); states.append(ns)
            out.append(ids[ns])
        trans.append(out); qi += 1
    return states, trans

def perron(trans, lo):
    n = len(trans)
    src = np.array([i for i in range(lo, n) for d in trans[i]], dtype=np.int64)
    dst = np.array([d for i in range(lo, n) for d in trans[i]], dtype=np.int64)
    assert (dst >= lo).all(), 'transition into a root'
    x = np.ones(n); x[:lo] = 0
    r = 0
    for it in range(20000):
        y = np.bincount(src, weights=x[dst], minlength=n)
        y = 0.5 * x + y                  # shifted to kill periodicity
        r_new = y.max() / x.max(); x = y / y.max()
        if it > 100 and abs(r_new - r) < 1e-14: break
        r = r_new
    return r_new - 0.5

if __name__ == '__main__':
    mode, RS = sys.argv[1], sys.argv[2]
    if mode == 'brute':
        N = int(sys.argv[3]); res = brute(RS, N)
        for k in range(12): print('brute R=%s type %d:' % (RS, k), ' '.join(map(str, res[k])))
    elif mode == 'wperron':                      # weighted Perron root of diag(P_deg/2^40) M' (float)
        K = int(sys.argv[3]); P = {0: 0.0, 1: int(sys.argv[4]) / 2 ** 40, 2: int(sys.argv[5]) / 2 ** 40, 3: 0.0}
        states, trans = autom(RS, K); n = len(trans)
        src = np.array([i for i in range(12, n) for d in trans[i]]); dst = np.array([d for i in range(12, n) for d in trans[i]])
        w = np.array([P[len(t)] for t in trans]); x = np.ones(n); x[:12] = 0
        for it in range(20000):
            y = w * np.bincount(src, weights=x[dst], minlength=n); y = 0.5 * x + y
            r = y.max() / x.max(); x = y / y.max()
        print('own weighted Perron R=%s K=%d P=%s,%s: %.10f' % (RS, K, sys.argv[4], sys.argv[5], r - 0.5))
    elif mode == 'autom':
        K = int(sys.argv[3]); N = int(sys.argv[4]) if len(sys.argv) > 4 else 0
        states, trans = autom(RS, K)
        degs = [len(t) for t in trans]
        hist = [sum(1 for d in degs[12:] if d == e) for e in range(4)]
        print('own autom R=%s K=%d: states=%d (roots 12) edges=%d non-root deg-hist %s, max non-root deg %d, root degs %s'
              % (RS, K, len(states), sum(degs), hist, max(degs[12:]), degs[:12]))
        print('  unweighted Perron root of M\' (float power iteration): %.10f' % perron(trans, 12))
        if N:
            BRS = sys.argv[5] if len(sys.argv) > 5 else RS   # negative control: brute force with another rule
            res = brute(BRS, N)
            allok = True
            for k in range(12):
                v = np.zeros(len(states)); v[k] = 1; an = []
                for n in range(N + 1):
                    an.append(int(round(v.sum())))
                    w = np.zeros(len(states))
                    for i in np.nonzero(v)[0]:
                        for d in trans[i]: w[d] += v[i]
                    v = w
                first = next((n for n in range(N + 1) if an[n] != res[k][n]), None)
                below = any(an[n] < res[k][n] for n in range(N + 1))
                if below: allok = False
                print('  type %2d: automaton=brute up to n=%s; automaton < brute anywhere: %s' % (k, N if first is None else first - 1, below))
            print('  COVERING', 'OK' if allok else 'VIOLATED')
