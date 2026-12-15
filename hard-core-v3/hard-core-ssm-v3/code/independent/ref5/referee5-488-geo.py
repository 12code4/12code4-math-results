#!/usr/bin/env python3
"""referee5-488-geo.py -- referee 5 (2026-12-05), independent of src/.

4.8^2 (truncated square) lattice built from true Euclidean geometry (regular octagons, unit edges):
  cell (a,b), centre c = (a,b)*L with L = 1+sqrt2, square of circumradius r = 1/sqrt2 with vertices
  E = c+(r,0), N = c+(0,r), W = c-(r,0), S = c-(0,r); edges E-N, N-W, W-S, S-E (square), E(a,b)-W(a+1,b) and
  N(a,b)-S(a,b+1) (connectors).

Modes
  check LAT [T]      edge lengths and angles of the true geometry; map file -> true geometry and check that it is a
                     graph isomorphism that preserves the ccw rotation at every vertex (window of radius 12 cells);
                     face tracing on the T x T torus (default T = 2,3,5): V-E+F, face sizes, faces at each vertex.
  brute RS N         free-walk counts from each of the 4 vertex types, n = 0..N, with my own reading of draft §6:
                     positions 1..deg-1 ccw after the back edge (true angles), rank(pos) = RS[pos-1], kill v_j by v_i
                     (1 <= i <= j-2, v_i ~ v_j) iff rank_i(exit v_{i+1}) < rank_i(v_j); no kills at i = 0.
"""
import sys, math
from collections import defaultdict

R2 = math.sqrt(2.0)
L = 1 + R2
r = 1 / R2
TYPES = "ENWS"
OFF = {'E': (r, 0.0), 'N': (0.0, r), 'W': (-r, 0.0), 'S': (0.0, -r)}

def pos(v):
    a, b, k = v
    ox, oy = OFF[k]
    return (a * L + ox, b * L + oy)

def nbrs(v):
    a, b, k = v
    sq = {'E': ('N', 'S'), 'N': ('E', 'W'), 'W': ('N', 'S'), 'S': ('E', 'W')}[k]
    out = [(a, b, t) for t in sq]
    if k == 'E': out.append((a + 1, b, 'W'))
    if k == 'W': out.append((a - 1, b, 'E'))
    if k == 'N': out.append((a, b + 1, 'S'))
    if k == 'S': out.append((a, b - 1, 'N'))
    return out

def ccw(v):
    """neighbours of v in ccw order of true angle (starting anywhere)"""
    px, py = pos(v)
    return sorted(nbrs(v), key=lambda u: math.atan2(pos(u)[1] - py, pos(u)[0] - px))

# ---------------------------------------------------------------- file lattice
def load_lat(fn):
    tok = open(fn).read().split()
    N, V = int(tok[0]), int(tok[1]); i = 2; cls = []
    for _ in range(V):
        x, y, d = int(tok[i]), int(tok[i + 1]), int(tok[i + 2]); i += 3
        e = [(int(tok[i + 2 * k]), int(tok[i + 2 * k + 1])) for k in range(d)]; i += 2 * d
        cls.append(((x, y), e))
    return N, cls

def check(lat, Ts):
    ok = True
    # 1. true geometry
    vs = [(a, b, k) for a in range(-2, 3) for b in range(-2, 3) for k in TYPES]
    for v in vs:
        ns = nbrs(v)
        assert len(set(ns)) == 3
        for u in ns:
            assert v in nbrs(u), "asymmetric"
            d = math.dist(pos(v), pos(u))
            if abs(d - 1) > 1e-12: ok = False; print("edge length", v, u, d)
        o = ccw(v); px, py = pos(v)
        angs = []
        for s in range(3):
            u1, u2 = o[s], o[(s + 1) % 3]
            a1 = math.atan2(pos(u1)[1] - py, pos(u1)[0] - px); a2 = math.atan2(pos(u2)[1] - py, pos(u2)[0] - px)
            angs.append(round(math.degrees((a2 - a1) % (2 * math.pi)), 9))
        if sorted(angs) != [90.0, 135.0, 135.0]: ok = False; print("angles", v, angs)
    print("true geometry: all edges length 1, angles 90/135/135 at every vertex:", ok)
    # 2. file -> true map.  file class c at point (x,y) mod N; guess the map by matching the 4 classes to E,N,W,S
    N, cls = load_lat(lat)
    print("file: period", N, "classes", [(c[0], len(c[1])) for c in cls])
    pts = {}
    def fclass(x, y):
        for ci, ((cx, cy), e) in enumerate(cls):
            if (x - cx) % N == 0 and (y - cy) % N == 0: return ci
        return None
    # file vertices in a window; graph from file
    W = 12
    fverts = [(x, y) for x in range(-N * W, N * W + 1) for y in range(-N * W, N * W + 1) if fclass(x, y) is not None]
    fset = set(fverts)
    def fnbrs(p):
        ci = fclass(*p); return [(p[0] + dx, p[1] + dy) for dx, dy in cls[ci][1]]
    def fccw(p):
        ci = fclass(*p)
        return [(p[0] + dx, p[1] + dy) for dx, dy in sorted(cls[ci][1], key=lambda e: math.atan2(e[1], e[0]))]
    # anchor: file point of class 0 maps to E of cell (0,0); BFS extends the map along matched rotations
    # (we do NOT assume a formula: the map is grown by the rotation systems and then checked globally)
    p0 = cls[0][0]
    fo = fccw(p0); to = ccw((0, 0, 'E'))
    best = None
    for shift in range(3):
        for refl in (False, True):
            # candidate local identification of neighbours
            tt = to[::-1] if refl else to
            m = {p0: (0, 0, 'E')}
            for s in range(3): m[fo[s]] = tt[(s + shift) % 3]
            # grow
            from collections import deque
            dq = deque([p0] + fo); bad = False; seen = set([p0])
            while dq and not bad:
                p = dq.popleft()
                if p in seen and p != p0 and all(q in m for q in fnbrs(p)): pass
                if max(abs(p[0]), abs(p[1])) > N * (W - 1): continue
                if p not in m: continue
                fp = fccw(p); tp = ccw(m[p]); tp = tp[::-1] if refl else tp
                # align by a mapped neighbour
                k = next((i for i, q in enumerate(fp) if q in m), None)
                if k is None: continue
                if m[fp[k]] not in tp: bad = True; break
                j = tp.index(m[fp[k]])
                for s in range(3):
                    q = fp[(k + s) % 3]; tq = tp[(j + s) % 3]
                    if q in m and m[q] != tq: bad = True; break
                    if q not in m: m[q] = tq; dq.append(q)
                seen.add(p)
            if bad: continue
            # global check on the window interior
            inner = [p for p in fverts if max(abs(p[0]), abs(p[1])) <= N * (W - 2)]
            if not all(p in m for p in inner): continue
            if len(set(m[p] for p in m)) != len(m): continue
            okk = True
            for p in inner:
                fp = fccw(p); tp = ccw(m[p]); tp = tp[::-1] if refl else tp
                img = [m[q] for q in fp]
                if not any(img == tp[s:] + tp[:s] for s in range(3)): okk = False; break
            if okk: best = (shift, refl, m); break
        if best: break
    if not best:
        print("NO rotation-preserving isomorphism found"); ok = False
    else:
        shift, refl, m = best
        print("file -> true geometry: graph isomorphism on the window (%d vertices checked), rotation %s" %
              (len([p for p in fverts if max(abs(p[0]), abs(p[1])) <= N * (W - 2)]),
               "REVERSED (mirror)" if refl else "PRESERVED (ccw = ccw)"))
        # class <-> vertex type, and translation compatibility
        typ = defaultdict(set); trans = set()
        for p, v in m.items():
            typ[fclass(*p)].add(v[2])
            # file translation by N corresponds to one cell?
        for p, v in m.items():
            q = (p[0] + N, p[1])
            if q in m: trans.add((m[q][0] - v[0], m[q][1] - v[1], m[q][2] == v[2]))
            q = (p[0], p[1] + N)
            if q in m: trans.add(('y', m[q][0] - v[0], m[q][1] - v[1], m[q][2] == v[2]))
        print("file class -> vertex type:", {c: sorted(t) for c, t in typ.items()})
        print("file translations (N,0),(0,N) act as cell translations:", sorted(trans, key=str))
        if refl: ok = False
    # 3. face tracing on the T x T torus of cells, using the FILE rotation (this is what arch_free uses)
    for T in Ts:
        M = N * T
        verts = [(x, y) for x in range(M) for y in range(M) if fclass(x, y) is not None]
        def tn(p): return [((p[0] + dx) % M, (p[1] + dy) % M) for dx, dy in sorted(cls[fclass(*p)][1], key=lambda e: math.atan2(e[1], e[0]))]
        rot = {p: tn(p) for p in verts}
        darts = [(p, q) for p in verts for q in rot[p]]
        assert all(len(set(rot[p])) == 3 for p in verts), "torus too small (multi-edges)"
        E = len(darts) // 2
        used = set(); faces = []
        for d0 in darts:
            if d0 in used: continue
            f = []; d = d0
            while d not in used:
                used.add(d); f.append(d[0])
                p, q = d
                # next dart: at q, the neighbour after p in cw order (= before p in ccw order) -> traces faces
                rq = rot[q]; i = rq.index(p); d = (q, rq[(i - 1) % 3])
            faces.append(f)
        Vn = len(verts); F = len(faces)
        sizes = defaultdict(int)
        for f in faces: sizes[len(f)] += 1
        simple = all(len(set(f)) == len(f) for f in faces)
        at = defaultdict(list)
        for f in faces:
            for p in f: at[p].append(len(f))
        vt = set(tuple(sorted(at[p])) for p in verts)
        print("torus %dx%d cells: V=%d E=%d F=%d  V-E+F=%d  face sizes %s  faces simple: %s  face sizes at vertices %s" %
              (T, T, Vn, E, F, Vn - E + F, dict(sizes), simple, vt))
        if Vn - E + F != 0 or dict(sizes) != {4: T * T, 8: T * T} or vt != {(4, 8, 8)} or not simple: ok = False
    print("CHECK", "OK" if ok else "FAILED")

# ---------------------------------------------------------------- brute force on the true geometry
def brute(rs, Nmax):
    rank = {p + 1: int(ch) for p, ch in enumerate(rs)}
    rotc = {}
    def rot(v):
        k = (v[2],)
        if k not in rotc:
            o = ccw((0, 0, v[2])); rotc[k] = [(u[0], u[1], u[2]) for u in o]
        return [(u[0] + v[0], u[1] + v[1], u[2]) for u in rotc[k]]
    def rank_at(prev, cur, x):
        o = rot(cur); ib = o.index(prev); ix = o.index(x)
        p = (ix - ib) % 3            # position 1..2 counter-clockwise after the back edge
        assert p in (1, 2)
        return rank[p]
    res = {}
    for t in TYPES:
        cnt = [0] * (Nmax + 1)
        walk = [(0, 0, t)]; idx = {walk[0]: 0}
        sys.setrecursionlimit(10000)
        def rec(n):
            cnt[n] += 1
            if n == Nmax: return
            cur = walk[n]
            for x in nbrs(cur):
                if x in idx: continue
                dead = False
                for y in nbrs(x):
                    i = idx.get(y)
                    if i is None or i < 1 or i > n - 1: continue        # 1 <= i <= j-2, j = n+1
                    if rank_at(walk[i - 1], walk[i], walk[i + 1]) < rank_at(walk[i - 1], walk[i], x):
                        dead = True; break
                if dead: continue
                walk.append(x); idx[x] = n + 1
                rec(n + 1)
                walk.pop(); del idx[x]
        rec(0)
        res[t] = cnt
        print("brute R=%s type %s n=0..%d: %s" % (rs, t, Nmax, " ".join(map(str, cnt))), flush=True)
    return res

if __name__ == "__main__":
    if sys.argv[1] == "check":
        check(sys.argv[2], [int(a) for a in sys.argv[3:]] or [2, 3, 5])
    elif sys.argv[1] == "brute":
        brute(sys.argv[2], int(sys.argv[3]))
