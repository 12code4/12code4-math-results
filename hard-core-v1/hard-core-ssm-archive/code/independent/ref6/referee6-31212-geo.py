#!/usr/bin/env python3
"""referee6 (2026-12-05): 3.12^2 (truncated hexagonal) lattice built from true Euclidean geometry.

Written from scratch; does not read src/ssm, psi_arch.py, arch_free internals or earlier referees' scripts.

Modes
  check LAT              rotation-preserving isomorphism file -> true lattice on a window, translation check,
                         face tracing on m x m tori of the file (V-E+F, face sizes at every vertex, simple faces),
                         contractibility of faces in the plane lift
  brute RS N             free-walk counts (draft.tex Sec. 6 rule, kills 1 <= i <= j-2) from each of the 6 vertex
                         types of the true lattice, n = 0..N
  autom RS K [lam_num lam_den P1 P2]
                         own suffix automaton (translation lumping, trimming: pop oldest while
                         stored steps + dist(oldest, current) > K): states, transitions, degree histogram,
                         unweighted Perron root; with P also the weighted Perron root (float, diagnostic)

True geometry. Honeycomb with unit edges: A(n) = n1 a1 + n2 a2, B(n) = A(n) + (0,1),
a1 = (sqrt3/2, 3/2), a2 = (-sqrt3/2, 3/2). Edge directions at A: e0 = (0,1), e1 = (-sqrt3/2,-1/2),
e2 = (sqrt3/2,-1/2); at B the negatives. Truncation: vertex (n1,n2,s,k) sits at site + r e_{s,k} with
r = 1/(2+sqrt3), so triangle sides r*sqrt3 equal connector length 1-2r (all edges equal: the 3.12^2 tiling).
Triangle edges (n,s,k)-(n,s,k'); connectors (n,A,k)-(n+delta_k,B,k), delta = (0,0),(-1,0),(0,-1).
"""
import sys, math, os
from collections import deque, Counter

S3 = math.sqrt(3.0)
A1 = (S3 / 2, 1.5); A2 = (-S3 / 2, 1.5)
EA = [(0.0, 1.0), (-S3 / 2, -0.5), (S3 / 2, -0.5)]
R = 1.0 / (2 + S3)
DELTA = [(0, 0), (-1, 0), (0, -1)]


def pos(v):
    n1, n2, s, k = v
    x = n1 * A1[0] + n2 * A2[0]; y = n1 * A1[1] + n2 * A2[1]
    e = EA[k]
    if s == 1:
        y += 1.0; e = (-e[0], -e[1])
    return (x + R * e[0], y + R * e[1])


def nbrs_raw(v):
    n1, n2, s, k = v
    out = [(n1, n2, s, kk) for kk in range(3) if kk != k]
    d = DELTA[k]
    if s == 0:
        out.append((n1 + d[0], n2 + d[1], 1, k))
    else:
        out.append((n1 - d[0], n2 - d[1], 0, k))
    return out


_rot = {}
def rot(v):
    """neighbours of v in ccw order (true geometry, atan2)."""
    key = (v[2], v[3])
    if key not in _rot:
        p = pos(v); nb = nbrs_raw(v)
        rel = [(n[0] - v[0], n[1] - v[1], n[2], n[3]) for n in nb]
        ang = []
        for n in nb:
            q = pos(n); ang.append(math.atan2(q[1] - p[1], q[0] - p[0]))
        order = sorted(range(3), key=lambda i: ang[i])
        # sanity: unit edge lengths, distinct angles
        for n in nb:
            q = pos(n); assert abs(math.hypot(q[0] - p[0], q[1] - p[1]) - (1 - 2 * R)) < 1e-12
        _rot[key] = [rel[i] for i in order]
    return [(v[0] + r[0], v[1] + r[1], r[2], r[3]) for r in _rot[key]]


TYPES = [(0, 0, s, k) for s in range(2) for k in range(3)]


def translate(v, t):
    return (v[0] + t[0], v[1] + t[1], v[2], v[3])


# ---------------- the .lat file ----------------
def load_lat(fn):
    with open(fn) as f:
        tok = f.read().split()
    N, V = int(tok[0]), int(tok[1]); i = 2
    cls = {}; edges = {}
    for c in range(V):
        x, y, d = int(tok[i]), int(tok[i + 1]), int(tok[i + 2]); i += 3
        ev = []
        for _ in range(d):
            ev.append((int(tok[i]), int(tok[i + 1]))); i += 2
        cls[(x % N, y % N)] = c
        edges[c] = ev
    return N, V, cls, edges


class FileLat:
    def __init__(self, fn):
        self.N, self.V, self.cls, self.edges = load_lat(fn)
        self.ccw = {}
        for c, ev in self.edges.items():
            self.ccw[c] = sorted(ev, key=lambda e: math.atan2(e[1], e[0]))
        self.cxy = {c: xy for xy, c in self.cls.items()}

    def cid(self, v):
        return self.cls[(v[0] % self.N, v[1] % self.N)]

    def rot(self, v):
        c = self.cid(v)
        return [(v[0] + e[0], v[1] + e[1]) for e in self.ccw[c]]


def check(fn):
    L = FileLat(fn)
    print(f"file {fn}: period {L.N}, {L.V} classes, degrees {sorted(set(len(e) for e in L.edges.values()))}")
    # symmetry of the file graph
    for c, ev in L.edges.items():
        x, y = L.cxy[c]
        for e in ev:
            w = (x + e[0], y + e[1])
            assert (w[0] % L.N, w[1] % L.N) in L.cls, "edge to non-vertex"
            assert (x, y) in [(w[0] + f[0], w[1] + f[1]) for f in L.edges[L.cid(w)]], "asymmetric"
    # --- isomorphism search: try every start image and alignment, both orientations
    start = L.cxy[0]
    RAD = 40
    results = []
    for T in TYPES:
        for shift in range(3):
            for orient in (+1, -1):
                f = {start: T}
                # alignment at start: file ccw neighbour i -> true ccw neighbour (shift + orient*i)
                fr = L.rot(start); tr = rot(T)
                q = deque()
                ok = True
                for i in range(3):
                    f[fr[i]] = tr[(shift + orient * i) % 3]
                    q.append((fr[i], start))
                dist = {start: 0}
                for i in range(3): dist[fr[i]] = 1
                while q and ok:
                    u, back = q.popleft()
                    if dist[u] >= RAD: continue
                    U = f[u]; ur = L.rot(u); Ur = rot(U)
                    ib = ur.index(back); Ib = Ur.index(f[back]) if f[back] in Ur else None
                    if Ib is None: ok = False; break
                    for i in range(3):
                        w = ur[(ib + i) % 3]; W = Ur[(Ib + orient * i) % 3]
                        if w in f:
                            if f[w] != W: ok = False; break
                        else:
                            f[w] = W; dist[w] = dist[u] + 1; q.append((w, u))
                if ok and len(set(f.values())) != len(f): ok = False
                if ok:
                    results.append((T, shift, orient, f))
    print(f"alignments consistent on a radius-{RAD} window: {len(results)} "
          f"(ccw-preserving: {sum(1 for r in results if r[2] == 1)}, orientation-reversing: {sum(1 for r in results if r[2] == -1)})")
    assert results, "NO ISOMORPHISM"
    T, shift, orient, f = [r for r in results if r[2] == 1][0] if any(r[2] == 1 for r in results) else results[0]
    print(f"using start image {T}, orientation {'ccw-preserving' if orient == 1 else 'reversing'}; mapped {len(f)} file vertices")
    # adjacency preserved both ways (bijective on neighbourhoods) for interior vertices
    nchk = 0
    for u, U in f.items():
        ur = L.rot(u)
        if all(w in f for w in ur):
            img = [f[w] for w in ur]; Ur = rot(U)
            assert sorted(img) == sorted(Ur), "adjacency not preserved"
            # rotation preserved: images in cyclic ccw order
            i0 = Ur.index(img[0])
            assert [Ur[(i0 + orient * i) % 3] for i in range(3)] == img, "rotation not preserved"
            nchk += 1
    print(f"adjacency and {'ccw' if orient == 1 else 'mirrored'} rotation preserved at {nchk} interior vertices")
    # translations
    for tv in [(L.N, 0), (0, L.N)]:
        diffs = set()
        for u, U in f.items():
            w = (u[0] + tv[0], u[1] + tv[1])
            if w in f:
                W = f[w]; assert W[2:] == U[2:], "translation changes type"
                diffs.add((W[0] - U[0], W[1] - U[1]))
        print(f"file translation {tv} -> true cell translation(s) {diffs}")
    cmap = {}
    for u, U in f.items():
        cmap.setdefault(L.cid(u), set()).add((U[2], U[3]))
    print("file class -> true type (s,k):", {c: sorted(v) for c, v in sorted(cmap.items())})
    assert all(len(v) == 1 for v in cmap.values()) and len(set(next(iter(v)) for v in cmap.values())) == 6
    # --- faces on tori (file rotation)
    for m in (1, 2, 3, 5):
        M = L.N * m
        verts = [(x, y) for x in range(M) for y in range(M) if (x % L.N, y % L.N) in L.cls]
        def tnb(v):
            return [((v[0] + e[0]) % M, (v[1] + e[1]) % M) for e in L.ccw[L.cid(v)]]
        darts = {(u, w) for u in verts for w in tnb(u)}
        E = len(darts) // 2
        seen = set(); faces = []
        for d0 in sorted(darts):
            if d0 in seen: continue
            face = []; d = d0
            while d not in seen:
                seen.add(d); face.append(d[0])
                u, v = d; vr = tnb(v); i = vr.index(u)
                d = (v, vr[(i - 1) % 3])          # next neighbour clockwise after the back edge
            assert d == d0
            faces.append(face)
        Fn = len(faces)
        simple = all(len(set(fc)) == len(fc) for fc in faces)
        atv = {v: [] for v in verts}
        for fc in faces:
            for v in fc: atv[v].append(len(fc))
        types = Counter(tuple(sorted(x)) for x in atv.values())
        print(f"torus {m}x{m}: V={len(verts)} E={E} F={Fn} V-E+F={len(verts) - E + Fn}; face sizes {dict(Counter(len(fc) for fc in faces))}; "
              f"all faces simple: {simple}; face sizes at vertices: {dict(types)}")
    # --- faces in the plane lift are closed (contractible) cycles of length 3 or 12
    cnt = Counter(); bad = 0
    for x in range(-3, 6):
        for y in range(-3, 6):
            if (x % L.N, y % L.N) not in L.cls: continue
            for w in L.rot((x, y)):
                d = ((x, y), w); face = [d[0]]
                for _ in range(40):
                    u, v = d; vr = L.rot(v); i = vr.index(u); d = (v, vr[(i - 1) % 3])
                    if d == ((x, y), w): break
                    face.append(d[0])
                else:
                    bad += 1; continue
                assert len(set(face)) == len(face)
                cnt[len(face)] += 1
    print(f"plane lift: faces through window darts close up with sizes {dict(cnt)}, non-closing {bad}")
    # straight-line drawing of the file has no crossing edges (optional: shows the drawing itself is planar)
    segs = []
    for x in range(-4, 8):
        for y in range(-4, 8):
            if (x % L.N, y % L.N) not in L.cls: continue
            for w in L.rot((x, y)):
                if (x, y) < w: segs.append(((x, y), w))
    def cross(a, b, c, d):
        def o(p, q, r): return (q[0] - p[0]) * (r[1] - p[1]) - (q[1] - p[1]) * (r[0] - p[0])
        if len({a, b, c, d}) < 4: return False
        return (o(a, b, c) * o(a, b, d) < 0) and (o(c, d, a) * o(c, d, b) < 0)
    nx = sum(1 for i in range(len(segs)) for j in range(i + 1, len(segs)) if cross(*segs[i], *segs[j]))
    print(f"file straight-line drawing: {len(segs)} edges in window, {nx} proper crossings")
    return f


# ---------------- free walks (draft.tex Sec. 6) ----------------
def rank_at(prev, cur, nxt, RS):
    r = rot(cur); ib = r.index(prev); p = (r.index(nxt) - ib) % 3
    assert p != 0
    return int(RS[p - 1])


def brute(RS, N, start):
    cnt = [0] * (N + 1)
    walk = [start]; onwalk = {start: 0}
    def rec(n):
        cnt[n] += 1
        if n == N: return
        cur = walk[-1]
        for X in rot(cur):
            if X in onwalk: continue
            killed = False
            for Y in rot(X):
                i = onwalk.get(Y)
                if i is None or i < 1 or i > n - 1: continue
                if rank_at(walk[i - 1], walk[i], walk[i + 1], RS) < rank_at(walk[i - 1], walk[i], X, RS):
                    killed = True; break
            if killed: continue
            walk.append(X); onwalk[X] = n + 1
            rec(n + 1)
            walk.pop(); del onwalk[X]
    rec(0)
    return cnt


# ---------------- own automaton ----------------
def build_dist(K):
    D = {}
    for T in TYPES:
        d = {T: 0}; q = deque([T])
        while q:
            u = q.popleft()
            if d[u] >= K: continue
            for w in rot(u):
                if w not in d: d[w] = d[u] + 1; q.append(w)
        D[(T[2], T[3])] = d
    return D


def autom(RS, K):
    D = build_dist(K)
    def dist(u, v):
        d = D[(u[2], u[3])].get((v[0] - u[0], v[1] - u[1], v[2], v[3]))
        return K + 1 if d is None else d
    def norm(st):
        t = (-st[0][0], -st[0][1]); return tuple(translate(v, t) for v in st)
    ids = {}; states = []
    for T in TYPES:
        ids[(T,)] = len(states); states.append((T,))
    adj = []
    i = 0
    while i < len(states):
        st = states[i]; L = len(st) - 1; cur = st[-1]; out = []
        for X in rot(cur):
            if X in st: continue
            killed = False
            for t in range(1, L):
                if X in rot(st[t]) and rank_at(st[t - 1], st[t], st[t + 1], RS) < rank_at(st[t - 1], st[t], X, RS):
                    killed = True; break
            if killed: continue
            ns = list(st) + [X]; n = len(ns) - 1; s0 = 0
            while (n - s0) + dist(ns[s0], X) > K: s0 += 1
            assert s0 < n
            key = norm(ns[s0:])
            if key not in ids:
                ids[key] = len(states); states.append(key)
            out.append(ids[key])
        adj.append(out); i += 1
    return states, adj


def perron(adj, w, lo0):
    import numpy as np
    n = len(adj)
    x = np.ones(n); x[:lo0] = 0
    src = np.array([i for i in range(lo0, n) for j in adj[i]], dtype=np.int64)
    dst = np.array([j for i in range(lo0, n) for j in adj[i]], dtype=np.int64)
    wt = np.array([w[len(adj[i])] if i >= lo0 else 0.0 for i in range(n)])
    lo = hi = None
    for it in range(200000):
        y = np.zeros(n); np.add.at(y, src, x[dst]); y *= wt
        y = y + 0.5 * x            # shift for aperiodicity
        r = y[lo0:] / x[lo0:]; m = x[lo0:] > 1e-250 * x.max()
        lo, hi = r[m].min() - 0.5, r[m].max() - 0.5
        x = y / y.max()
        if hi - lo < 1e-13 * hi: break
    return lo, hi


def main():
    mode = sys.argv[1]
    if mode == "check":
        check(sys.argv[2])
    elif mode == "brute":
        RS, N = sys.argv[2], int(sys.argv[3])
        for T in TYPES:
            print(f"type {T[2:]} ({'AB'[T[2]]}{T[3]}):", " ".join(map(str, brute(RS, N, T))), flush=True)
    elif mode == "autom":
        RS, K = sys.argv[2], int(sys.argv[3])
        import time; t0 = time.time()
        states, adj = autom(RS, K)
        ne = sum(len(a) for a in adj)
        hist = Counter(len(a) for a in adj)
        into_root = any(j < 6 for a in adj for j in a)
        print(f"own autom R={RS} K={K}: states={len(states)} (roots 6) edges={ne} edge-into-root={int(into_root)} "
              f"deg-hist: {' '.join(str(hist.get(d, 0)) for d in range(4))} ({time.time() - t0:.1f}s)", flush=True)
        lo, hi = perron(adj, [1, 1, 1, 1], 6)
        print(f"  unweighted Perron(M') bracket [{lo:.12f}, {hi:.12f}]")
        BN = int(os.environ.get("BN", "0"))
        if BN > 0:      # automaton walk counts from each root vs own brute force (covering: >=, equal for small n)
            for r, T in enumerate(TYPES):
                b = brute(RS, BN, T); a = {r: 1}; res = []
                for n in range(BN + 1):
                    res.append(sum(a.values()))
                    na = {}
                    for s, c in a.items():
                        for j in adj[s]: na[j] = na.get(j, 0) + c
                    a = na
                first = next((n for n in range(BN + 1) if res[n] != b[n]), None)
                print(f"  root {T[2:]}: automaton counts = own brute force for n <= {BN}: {first is None}"
                      f"{'' if first is None else f' (first diff n={first}, automaton >= brute: {all(x >= y for x, y in zip(res, b))})'}")
        if len(sys.argv) > 4:
            ln, ld, P1, P2 = map(int, sys.argv[4:8])
            w = [0.0, P1 / 2 ** 40, P2 / 2 ** 40, P2 / 2 ** 40]
            lo, hi = perron(adj, w, 6)
            print(f"  weighted Perron(diag(P)M') bracket [{lo:.12f}, {hi:.12f}]")


if __name__ == "__main__":
    main()
