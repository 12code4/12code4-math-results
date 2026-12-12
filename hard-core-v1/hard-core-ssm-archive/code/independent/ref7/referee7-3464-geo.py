#!/usr/bin/env python3
"""referee7 (3.4.6.4): lattice from true geometry, embedding check against the .lat file,
independent brute-force free-walk enumerator and independent suffix automaton.

True geometry.  Regular hexagons of side 1 centred at C(n1,n2) = n1*A1 + n2*A2 with
A1 = (1+sqrt3)(cos30, sin30), A2 = (1+sqrt3)(0, 1); hexagon vertex k (k = 0..5) at C + (cos 60k, sin 60k).
Edges = pairs at Euclidean distance 1.  Squares sit between adjacent hexagons and triangles where three
hexagons meet (the rhombitrihexagonal tiling 3.4.6.4).  Vertex = (n1, n2, k).  Rotation = ccw (atan2) order
of the true edge vectors.

Rule (paper Sec. 6, my reading): entering v_i (i >= 1) along v_{i-1}v_i, the other edges get positions
1..3 counter-clockwise starting after the back edge; rank(pos) = RS[pos-1].  Walk dies at v_j if some
v_i with 1 <= i <= j-2 is adjacent to v_j and rank_i(v_{i+1}) < rank_i(v_j).  No kills at i = 0.

Usage:
  referee7-3464-geo.py check LAT [R]          embedding / isomorphism / translations / faces / crossings
  referee7-3464-geo.py brute RS N             free-walk counts from each of the 6 vertex types
  referee7-3464-geo.py autom RS K [LN LD P1 P2 P3] [BN=n env: compare root counts with brute to n]
"""
import sys, os, math, itertools
from collections import deque, defaultdict

S3 = math.sqrt(3.0)
A1 = ((1 + S3) * math.cos(math.pi / 6), (1 + S3) * math.sin(math.pi / 6))
A2 = (0.0, 1 + S3)


def pos(v):
    n1, n2, k = v
    return (n1 * A1[0] + n2 * A2[0] + math.cos(math.pi * k / 3),
            n1 * A1[1] + n2 * A2[1] + math.sin(math.pi * k / 3))


# neighbour template per type: list of (dn1, dn2, k') in ccw order
NB = {}
for k in range(6):
    p = pos((0, 0, k))
    cand = []
    for d1 in range(-2, 3):
        for d2 in range(-2, 3):
            for k2 in range(6):
                if (d1, d2, k2) == (0, 0, k):
                    continue
                q = pos((d1, d2, k2))
                dd = math.hypot(q[0] - p[0], q[1] - p[1])
                if abs(dd - 1) < 1e-9:
                    cand.append(((d1, d2, k2), math.atan2(q[1] - p[1], q[0] - p[0])))
                elif dd < 1 - 1e-6:
                    raise SystemExit('two vertices closer than 1')
    cand.sort(key=lambda c: c[1])
    NB[k] = [c[0] for c in cand]
    assert len(NB[k]) == 4, (k, NB[k])


def tnbrs(v):
    n1, n2, k = v
    return [(n1 + a, n2 + b, c) for (a, b, c) in NB[k]]


def trot_index(v, w):
    """ccw index of neighbour w at v in the true geometry"""
    n1, n2, k = v
    return NB[k].index((w[0] - n1, w[1] - n2, w[2]))


# ---------------------------------------------------------------- .lat file graph
def load_lat(fn):
    with open(fn) as f:
        tok = f.read().split()
    N, V = int(tok[0]), int(tok[1]); i = 2
    cls = {}
    for c in range(V):
        x, y, d = int(tok[i]), int(tok[i + 1]), int(tok[i + 2]); i += 3
        ed = []
        for _ in range(d):
            ed.append((int(tok[i]), int(tok[i + 1]))); i += 2
        ed.sort(key=lambda e: math.atan2(e[1], e[0]))           # ccw by atan2 of the raw vectors
        cls[(x % N, y % N)] = (c, ed)
    return N, cls


def fnbrs(N, cls, v):
    c, ed = cls[(v[0] % N, v[1] % N)]
    return [(v[0] + dx, v[1] + dy) for dx, dy in ed]


def check(fn, R=30):
    N, cls = load_lat(fn)
    print(f'file {fn}: period {N}, {len(cls)} classes, degrees {[len(e) for c, e in cls.values()]}')
    # symmetric adjacency
    for (x, y), (c, ed) in cls.items():
        for dx, dy in ed:
            w = (x + dx, y + dy)
            assert (w[0] % N, w[1] % N) in cls, 'edge to non-vertex'
            assert (-dx, -dy) in cls[(w[0] % N, w[1] % N)][1], 'asymmetric'
    # true-geometry sanity: degree 4, face sizes around each type (3,4,6,4) by tracing in the plane
    def tface(v, w):          # face to the left of dart v->w, true geometry
        n = 0; a, b = v, w
        while True:
            n += 1
            nb = tnbrs(b); j = nb.index(a)
            a, b = b, nb[(j - 1) % 4]          # next edge clockwise from the back edge
            if (a, b) == (v, w):
                return n
            if n > 50:
                return -1
    for k in range(6):
        v = (0, 0, k)
        print(f'  true type {k}: faces in ccw order = {[tface(v, w) for w in tnbrs(v)]}')
    # window of file vertices
    seed = min(cls.keys())
    seed = (seed[0], seed[1])
    dist = {seed: 0}; dq = deque([seed]); order = [seed]
    while dq:
        v = dq.popleft()
        if dist[v] >= R:
            continue
        for w in fnbrs(N, cls, v):
            if w not in dist:
                dist[w] = dist[v] + 1; dq.append(w); order.append(w)
    interior = [v for v in order if dist[v] < R]
    print(f'  window: {len(order)} file vertices (radius {R}), {len(interior)} interior')
    # isomorphism growth
    found = []
    for k0 in range(6):
        for r0 in range(4):
            for sg in (1, -1):
                phi = {seed: (0, 0, k0)}
                align = {seed: (0, r0)}       # file rot index 0 <-> true rot index r0
                ok = True; dq = deque([seed])
                while dq and ok:
                    v = dq.popleft()
                    if dist[v] >= R:
                        continue
                    fv = fnbrs(N, cls, v); tv = tnbrs(phi[v]); i0, j0 = align[v]
                    for m in range(4):
                        w = fv[(i0 + m) % 4]; tw = tv[(j0 + sg * m) % 4]
                        # alignment at w: file index of v at w <-> true index of phi(v) at tw
                        fi = fnbrs(N, cls, w).index(v); tj = tnbrs(tw).index(phi[v])
                        if w in phi:
                            if phi[w] != tw:
                                ok = False; break
                            # check rotation consistency: same alignment up to the fixed orientation
                            a_i, a_j = align[w]
                            if (tj - a_j) % 4 != (sg * (fi - a_i)) % 4:
                                ok = False; break
                        else:
                            phi[w] = tw; align[w] = (fi, tj); dq.append(w)
                if ok:
                    inj = len(set(phi.values())) == len(phi)
                    found.append((k0, r0, sg, inj, phi))
    pres = [f for f in found if f[2] == 1 and f[3]]
    rev = [f for f in found if f[2] == -1 and f[3]]
    print(f'  consistent alignments: {len(pres)} rotation-preserving (ccw), {len(rev)} orientation-reversing; '
          f'all injective: {all(f[3] for f in found)}')
    if not pres:
        print('  NO rotation-preserving isomorphism'); return
    # edges preserved both ways on the interior (graph isomorphism of the window, not just a homomorphism)
    for (k0, r0, sg, inj, phi) in pres + rev:
        for v in interior:
            fs = sorted(phi[w] for w in fnbrs(N, cls, v)); ts = sorted(tnbrs(phi[v]))
            assert fs == ts, 'neighbourhood not mapped onto neighbourhood'
    print(f'  every alignment maps N(v) onto N(phi(v)) for all {len(interior)} interior vertices')
    # translations and classes for each rotation-preserving alignment
    for (k0, r0, sg, inj, phi) in pres:
        tr = {}
        for sh in ((N, 0), (0, N)):
            vecs = set()
            for v in interior:
                w = (v[0] + sh[0], v[1] + sh[1])
                if w in phi:
                    a, b = phi[v], phi[w]
                    vecs.add((b[0] - a[0], b[1] - a[1], a[2] == b[2]))
            tr[sh] = vecs
        t1 = list(tr[(N, 0)]); t2 = list(tr[(0, N)])
        det = t1[0][0] * t2[0][1] - t1[0][1] * t2[0][0] if len(t1) == 1 and len(t2) == 1 else None
        typemap = defaultdict(set)
        for v in interior:
            typemap[cls[(v[0] % N, v[1] % N)][0]].add(phi[v][2])
        print(f'    seed type {k0}, edge {r0}: file shift ({N},0) -> {t1}, (0,{N}) -> {t2}, det {det}; '
              f'class -> type {dict((c, sorted(s)) for c, s in sorted(typemap.items()))}')
    # torus faces of the file graph with its atan2 rotation
    for m in (1, 2, 3, 5):
        P = N * m
        verts = [(x, y) for x in range(P) for y in range(P) if (x % N, y % N) in cls]
        def nb(v):
            return [((v[0] + dx) % P, (v[1] + dy) % P) for dx, dy in cls[(v[0] % N, v[1] % N)][1]]
        darts = {}
        nf = 0; sizes = defaultdict(int); fsz = {}
        for v in verts:
            for w in nb(v):
                if (v, w) in darts:
                    continue
                cyc = []; a, b = v, w
                while (a, b) not in darts:
                    darts[(a, b)] = nf; cyc.append((a, b))
                    n2 = nb(b); j = n2.index(a)
                    a, b = b, n2[(j - 1) % len(n2)]
                fsz[nf] = len(cyc); simple = len({x for x, y in cyc}) == len(cyc)
                sizes[(len(cyc), simple)] += 1; nf += 1
        E = sum(len(nb(v)) for v in verts) // 2
        # face sizes around each vertex in ccw order: sector after edge to w is the face left of v->w
        pats = set()
        for v in verts:
            s = tuple(fsz[darts[(v, w)]] for w in nb(v))
            rots = [s[i:] + s[:i] for i in range(4)]
            pats.add(min(rots))
        print(f'  torus {m}x{m} periods: V={len(verts)} E={E} F={nf} V-E+F={len(verts) - E + nf}; '
              f'faces (size, simple): {dict(sizes)}; vertex face cycles {pats}')
    # straight-line crossings of the file drawing in the window
    segs = set()
    for v in order:
        if dist[v] <= 8:
            for w in fnbrs(N, cls, v):
                segs.add(tuple(sorted((v, w))))
    segs = list(segs)
    def cross(s, t):
        (a, b), (c, d) = s, t
        if len({a, b, c, d}) < 4:
            return False
        def o(p, q, r):
            return (q[0] - p[0]) * (r[1] - p[1]) - (q[1] - p[1]) * (r[0] - p[0])
        d1, d2, d3, d4 = o(a, b, c), o(a, b, d), o(c, d, a), o(c, d, b)
        if (d1 > 0 > d2 or d1 < 0 < d2) and (d3 > 0 > d4 or d3 < 0 < d4):
            return True
        if 0 in (d1, d2, d3, d4):
            # collinear touching: check point on segment
            def on(p, q, r):
                return min(p[0], q[0]) <= r[0] <= max(p[0], q[0]) and min(p[1], q[1]) <= r[1] <= max(p[1], q[1])
            return (d1 == 0 and on(a, b, c)) or (d2 == 0 and on(a, b, d)) or (d3 == 0 and on(c, d, a)) or (d4 == 0 and on(c, d, b))
        return False
    nc = sum(1 for s, t in itertools.combinations(segs, 2) if cross(s, t))
    print(f'  straight-line file drawing: {nc} crossings/touchings among {len(segs)} edges (radius 8 window)')


# ---------------------------------------------------------------- rule
def make_rank(rs):
    return {p + 1: int(ch) for p, ch in enumerate(rs)}


def rank_at(RANK, back, v, w):
    """rank of neighbour w at v when entered from back"""
    ib = trot_index(v, back); iw = trot_index(v, w)
    p = (iw - ib) % 4
    assert p != 0
    return RANK[p]


def brute(rs, N):
    RANK = make_rank(rs)
    res = []
    for k in range(6):
        cnt = [0] * (N + 1)
        walk = [(0, 0, k)]; idx = {(0, 0, k): 0}
        def rec():
            n = len(walk) - 1
            cnt[n] += 1
            if n == N:
                return
            for X in tnbrs(walk[-1]):
                if X in idx:
                    continue
                bad = False
                for Y in tnbrs(X):
                    i = idx.get(Y)
                    if i is None or i < 1 or i > n - 1:
                        continue
                    if rank_at(RANK, walk[i - 1], walk[i], walk[i + 1]) < rank_at(RANK, walk[i - 1], walk[i], X):
                        bad = True; break
                if bad:
                    continue
                walk.append(X); idx[X] = n + 1
                rec()
                walk.pop(); del idx[X]
        rec()
        res.append(cnt)
    return res


# ---------------------------------------------------------------- automaton
def bfs_dist(K):
    D = {}
    for k in range(6):
        s = (0, 0, k); d = {s: 0}; dq = deque([s])
        while dq:
            v = dq.popleft()
            if d[v] >= K:
                continue
            for w in tnbrs(v):
                if w not in d:
                    d[w] = d[v] + 1; dq.append(w)
        D[k] = d
    return D


def autom(rs, K, lamP=None, BN=0):
    import numpy as np
    RANK = make_rank(rs)
    DI = bfs_dist(K)
    def dist(a, b):
        return DI[a[2]].get((b[0] - a[0], b[1] - a[1], b[2]), K + 1)
    def key(st):
        u0 = st[0]
        return tuple((v[0] - u0[0], v[1] - u0[1], v[2]) for v in st)
    ids = {}; states = []
    for k in range(6):
        st = ((0, 0, k),); ids[key(st)] = len(states); states.append(st)
    trans = []
    q = 0
    while q < len(states):
        st = states[q]; L = len(st) - 1; cur = st[-1]
        out = []
        for X in tnbrs(cur):
            if X in st:
                continue
            bad = False
            for t in range(1, L):
                if X in tnbrs(st[t]):
                    if rank_at(RANK, st[t - 1], st[t], st[t + 1]) < rank_at(RANK, st[t - 1], st[t], X):
                        bad = True; break
            if bad:
                continue
            ns = st + (X,); s0 = 0; n = len(ns) - 1
            while (n - s0) + dist(ns[s0], X) > K:
                s0 += 1
            assert s0 < n
            ns = ns[s0:]
            kk = key(ns)
            if kk not in ids:
                ids[kk] = len(states); states.append(kk)   # store normalised suffix
            out.append(ids[kk])
        trans.append(out)
        q += 1
    NS = len(states); NE = sum(len(o) for o in trans)
    deg = np.array([len(o) for o in trans])
    hist = np.bincount(deg, minlength=5)
    intoroot = any(d < 6 for o in trans for d in o)
    print(f'own autom R={rs} K={K}: states={NS} transitions={NE} deg-hist {" ".join(map(str, hist))} '
          f'edge-into-root={int(intoroot)} max-nonroot-deg={deg[6:].max()}')
    rp = np.zeros(NS + 1, dtype=np.int64); rp[1:] = np.cumsum(deg)
    dst = np.array([d for o in trans for d in o], dtype=np.int64)
    src = np.repeat(np.arange(NS), deg)
    def perron(w):
        x = np.ones(NS); x[:6] = 0
        lo = hi = 0
        for it in range(200000):
            y = np.bincount(src, weights=x[dst], minlength=NS) * w[deg]
            y[:6] = 0
            m = y[6:].max()
            if it % 50 == 49:
                mask = x[6:] > 1e-250 * x[6:].max()
                r = y[6:][mask] / x[6:][mask]
                lo, hi = r.min(), r.max()
                if hi - lo < 1e-13 * hi:
                    break
            x = (y + 0.5 * x) / (m + 0.5)
        return lo, hi
    lo, hi = perron(np.ones(5))
    print(f'  unweighted Perron(M\') float [{lo:.12f}, {hi:.12f}]')
    if lamP:
        Ps = [0.0] + [p / 2 ** 40 for p in lamP] + [0.0] * 3
        lo, hi = perron(np.array(Ps[:5]))
        print(f'  weighted Perron with P = {lamP}: [{lo:.12f}, {hi:.12f}]')
    if BN:
        b = brute(rs, BN)
        for k in range(6):
            a = np.zeros(NS); a[k] = 1; cnt = []
            for n in range(BN + 1):
                cnt.append(int(round(a.sum())))
                a = np.bincount(dst, weights=a[src], minlength=NS)
            eq = max([n for n in range(BN + 1) if cnt[:n + 1] == b[k][:n + 1]])
            ge = all(c >= d for c, d in zip(cnt, b[k]))
            print(f'  root type {k}: automaton counts {cnt}; equal to own brute force up to n={eq}; >= brute everywhere: {ge}')


def main():
    a = sys.argv
    if a[1] == 'check':
        check(a[2], int(a[3]) if len(a) > 3 else 30)
    elif a[1] == 'brute':
        res = brute(a[2], int(a[3]))
        for k, c in enumerate(res):
            print(f'own brute R={a[2]} type {k} n=0..{a[3]}: {" ".join(map(str, c))}')
    elif a[1] == 'autom':
        lamP = [int(x) for x in a[6:9]] if len(a) > 6 else None
        autom(a[2], int(a[3]), lamP, int(os.environ.get('BN', '0')))


if __name__ == '__main__':
    main()
