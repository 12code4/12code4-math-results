#!/usr/bin/env python3
"""referee10 (2026-12-05), 3^3.4^2 lattice: own free-walk enumeration and own suffix automaton.

Independent of the .lat file and of arch_free: the lattice is the elongated triangular tiling in
true geometry (coordinates (u, r), u = 2X, row r; rows 2m,2m+1 joined by unit squares, rows 2m+1,2m+2
by equilateral triangles; edges = Euclidean distance 1; rotation = ccw by true angle).  Translation
group <(2,0),(1,2)>, vertex classes = r mod 2.

Rule (rank string RS on positions 1..4 ccw after the back edge): appending X to v_0..v_n is rejected if
X is visited, or if some v_i, 1 <= i <= n-1, is adjacent to X with rank_i(v_{i+1}) < rank_i(X).

  brute RS N            counts of free walks of length n = 0..N from each class (tree T^+)
  autom RS K [P|-] [BN] suffix automaton: state = (class of u_0, offsets of u_1..u_L from u_0) after
                        translating u_0 to its class representative; step rejected if X stored, or a kill
                        at a stored u_t with 1 <= t <= L-1; then drop the oldest while
                        (#stored steps) + dist(oldest, X) > K.  Prints states (incl. 2 roots),
                        transitions, degree histogram, max non-root degree, edges into roots,
                        unweighted Perron root of M' (non-root part) and weighted Perron root of
                        diag(P_deg/2^40) M' for P given as P1,P2,P3,P4 (comma list).  With BN: own replay
                        harness (brute tree to depth BN vs automaton transitions and history states).
"""
import sys, math
from collections import deque
import numpy as np
S3 = math.sqrt(3.0)
def off(r): return (r // 2) % 2
def isv(u, r): return (u - off(r)) % 2 == 0
def hval(r): m, e = divmod(r, 2); return (m + e) + m * S3 / 2
def nbrs_true(u, r):
    out = []
    for dr in (-1, 0, 1):
        for du in range(-4, 5):
            if (du, dr) == (0, 0) or not isv(u + du, r + dr): continue
            dd = (du / 2) ** 2 + (hval(r + dr) - hval(r)) ** 2
            if abs(dd - 1) < 1e-9: out.append((du, dr))
    return sorted(out, key=lambda e: math.atan2(hval(r + e[1]) - hval(r), e[0] / 2))
REP = [(0, 0), (0, 1)]
OFFS = [nbrs_true(*REP[c]) for c in (0, 1)]   # ccw neighbour offsets per class (by r mod 2)
assert all(len(o) == 5 for o in OFFS)
def cls(v): return v[1] % 2
def nb(v): return [(v[0] + a, v[1] + b) for a, b in OFFS[cls(v)]]
def rank_fn(RS):
    R = [int(ch) for ch in RS]
    def rank(prev, cur, nxt):
        o = OFFS[cls(cur)]
        ib = o.index((prev[0] - cur[0], prev[1] - cur[1])); ie = o.index((nxt[0] - cur[0], nxt[1] - cur[1]))
        pos = (ie - ib) % 5
        assert pos != 0
        return R[pos - 1]
    return rank
def adj(a, b): return (b[0] - a[0], b[1] - a[1]) in OFFS[cls(a)]

def brute(RS, N):
    rank = rank_fn(RS)
    res = []
    for c in (0, 1):
        cnt = [0] * (N + 1); walk = [REP[c]]; idx = {REP[c]: 0}
        def rec(n):
            cnt[n] += 1
            if n == N: return
            cur = walk[n]
            for X in nb(cur):
                if X in idx: continue
                bad = False
                for Y in nb(X):
                    i = idx.get(Y)
                    if i is None or i < 1 or i > n - 1: continue
                    if rank(walk[i - 1], walk[i], walk[i + 1]) < rank(walk[i - 1], walk[i], X): bad = True; break
                if bad: continue
                walk.append(X); idx[X] = n + 1
                rec(n + 1)
                walk.pop(); del idx[X]
        rec(0)
        res.append(cnt)
    return res

def bfs_dist(K):
    D = []
    for c in (0, 1):
        s = REP[c]; dist = {s: 0}; q = deque([s])
        while q:
            v = q.popleft()
            if dist[v] >= K + 1: continue
            for w in nb(v):
                if w not in dist: dist[w] = dist[v] + 1; q.append(w)
        D.append({(w[0] - s[0], w[1] - s[1]): dd for w, dd in dist.items()})
    return D
def autom(RS, K, Pw=None, BN=0):
    rank = rank_fn(RS); DD = bfs_dist(K)
    def dist(a, b):
        return DD[cls(a)].get((b[0] - a[0], b[1] - a[1]), 10 ** 9)   # translation of a to its rep
    def normalize(pts):
        u0 = pts[0]; c = cls(u0); t = (REP[c][0] - u0[0], REP[c][1] - u0[1])
        assert t[1] % 2 == 0 and (t[0] - t[1] // 2) % 2 == 0      # t is a lattice translation
        return tuple((p[0] + t[0], p[1] + t[1]) for p in pts)
    states = {}; order = []
    for c in (0, 1):
        key = ('root', c); states[key] = len(order); order.append(key)
    succ = []; qi = 0; lab = {}
    while qi < len(order):
        key = order[qi]; qi += 1
        pts = [REP[key[1]]] if key[0] == 'root' else list(key)
        L = len(pts) - 1; cur = pts[-1]; out = []
        stored = set(pts)
        for X in nb(cur):
            if X in stored: continue
            bad = False
            for t in range(1, L):
                if adj(pts[t], X) and rank(pts[t - 1], pts[t], pts[t + 1]) < rank(pts[t - 1], pts[t], X): bad = True; break
            if bad: continue
            np_ = pts + [X]; s0 = 0; n = len(np_) - 1
            while (n - s0) + dist(np_[s0], X) > K: s0 += 1
            assert s0 < n
            nk = normalize(np_[s0:])
            if nk not in states: states[nk] = len(order); order.append(nk)
            out.append(states[nk]); lab.setdefault(qi - 1, {})[(X[0] - cur[0], X[1] - cur[1])] = states[nk]
        succ.append(out)
    NS = len(order); deg = np.array([len(o) for o in succ])
    SRC = np.repeat(np.arange(NS), deg); DST = np.array([d for o in succ for d in o], dtype=np.int64)
    def _push(a): return np.bincount(DST, weights=a[SRC], minlength=NS)
    E = int(deg.sum()); hist = np.bincount(deg, minlength=6)
    into_root = any(d < 2 for o in succ for d in o); maxnr = int(deg[2:].max())
    print("own autom R=%s K=%d: states=%d (roots 2) edges=%d edge-into-root=%d max-nonroot-deg=%d deg-hist: %s"
          % (RS, K, NS, E, int(into_root), maxnr, " ".join(str(int(h)) for h in hist)))
    src = np.repeat(np.arange(NS), deg); dst = np.array([d for o in succ for d in o], dtype=np.int64)
    m = src >= 2
    src, dst = src[m], dst[m]
    def perron(w):
        """shifted power iteration x <- (W M' x + x/2)/norm; Collatz-Wielandt ratios over states with
        x_i > 1e-200 max x (states with no path to the top class decay away), as in a float bracket"""
        x = np.ones(NS); x[:2] = 0; lo, hi = 0.0, 1e300
        for it in range(1, 100001):
            y = np.bincount(src, weights=x[dst], minlength=NS) * w
            if it % 20 == 0:
                nz = x > 1e-200 * x.max(); nz[:2] = False
                rat = y[nz] / x[nz]; lo, hi = rat.min(), rat.max()
                if hi - lo < 1e-12 * hi: break
            x = (y + 0.5 * x); x[:2] = 0; x /= x.max()
        return lo, hi
    lo, hi = perron(np.ones(NS))
    print("  unweighted Perron(M') bracket [%.12f, %.12f]" % (lo, hi))
    if Pw:
        w = np.array([0.0] + [p / 2 ** 40 for p in Pw] + [0.0])[deg]
        lo, hi = perron(w)
        print("  weighted Perron(diag(P)M') bracket [%.12f, %.12f]" % (lo, hi))
    if BN:
        # replay: walk the brute-force tree T^+ to depth BN; carry the automaton state along the
        # transition labels; at every node compare with the trimmed, normalised suffix of the full
        # history; also compare path counts a_n (automaton, from the root) with c_n (brute)
        import os
        rrank = rank_fn(os.environ.get("REPLAY_RS", RS))   # sabotage control: brute tree under another rule
        for c in (0, 1):
            walk = [REP[c]]; idx = {REP[c]: 0}; viol = [0, 0, 0, 0]; cnt = [0] * (BN + 1)
            def rec(n, sid, s0):
                cnt[n] += 1
                if n == BN: return
                cur = walk[n]; nch = 0
                for X in nb(cur):
                    if X in idx: continue
                    bad = False
                    for Y in nb(X):
                        i = idx.get(Y)
                        if i is None or i < 1 or i > n - 1: continue
                        if rrank(walk[i - 1], walk[i], walk[i + 1]) < rrank(walk[i - 1], walk[i], X): bad = True; break
                    if bad: continue
                    nch += 1; viol[3] += 1
                    nxt = lab.get(sid, {}).get((X[0] - cur[0], X[1] - cur[1]))
                    if nxt is None: viol[0] += 1; continue
                    walk.append(X); idx[X] = n + 1
                    t0 = s0
                    while (n + 1 - t0) + dist(walk[t0], X) > K: t0 += 1
                    if states.get(normalize(walk[t0:])) != nxt: viol[1] += 1
                    rec(n + 1, nxt, t0)
                    walk.pop(); del idx[X]
                if nch > deg[sid]: viol[2] += 1
            rec(0, c, 0)
            a = np.zeros(NS); a[c] = 1; an = []
            for n in range(BN + 1):
                an.append(int(round(a.sum())))
                a = _push(a)
            print("  own replay class %d to n=%d: a_n=%s c_n=%s equal=%s; free nodes %d, rejected %d, state mismatch %d, degree violations %d"
                  % (c, BN, an, cnt, an == cnt, viol[3], viol[0], viol[1], viol[2]))
    return NS, E, hist

if __name__ == "__main__":
    mode, RS = sys.argv[1], sys.argv[2]
    if mode == "brute":
        N = int(sys.argv[3])
        for c, cnt in enumerate(brute(RS, N)):
            print("own brute R=%s class %d n=0..%d: %s" % (RS, c, N, " ".join(map(str, cnt))))
    else:
        K = int(sys.argv[3]); Pw = [int(x) for x in sys.argv[4].split(",")] if len(sys.argv) > 4 and sys.argv[4] != "-" else None
        BN = int(sys.argv[5]) if len(sys.argv) > 5 else 0
        autom(RS, K, Pw, BN)
