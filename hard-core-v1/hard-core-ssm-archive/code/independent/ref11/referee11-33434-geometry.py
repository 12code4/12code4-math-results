"""Referee 11 (3^2.4.3.4 = snub square tiling), 2026-12-05: true Euclidean geometry, the .lat file as a
rotation system, isomorphism, translations, rule 0321 in geometric terms.

True geometry (unit edges).  L = (1+sqrt3)/sqrt2 (period).  Squares of side 1 (circumradius 1/sqrt2):
  type A centred at L(i, j), vertices at angles 60 + 90k degrees,
  type B centred at L(i+1/2, j+1/2), vertices at angles 30 + 90k degrees.
Every vertex lies on one A and one B square.  Edges = vertex pairs at Euclidean distance 1.  We then
CHECK (not assume) that this is the 3.3.4.3.4 tiling: degree 5, all faces traced from the true ccw
rotation are unit equilateral triangles or unit squares, and the cyclic face sequence at every vertex
is (3,3,4,3,4).  Vertices are labelled (i, j, c): cell (i, j) of the translation lattice L Z^2 and one
of 4 classes c (the 4 vertices of the A square at L(0,0)), so translations act on (i, j).

Usage: python3 referee11-33434-geometry.py [LATFILE]
"""
import math, sys, itertools
from collections import deque

S2, S3 = math.sqrt(2.0), math.sqrt(3.0)
LP = (1 + S3) / S2
R = 1 / S2
TOL = 1e-9


def base_vertices():
    """the 4 vertices of the A square at the origin = class representatives (cell (0,0))."""
    return [(R * math.cos(math.radians(60 + 90 * k)), R * math.sin(math.radians(60 + 90 * k))) for k in range(4)]


BASE = base_vertices()


def pos(v):
    i, j, c = v
    return (BASE[c][0] + LP * i, BASE[c][1] + LP * j)


def all_square_vertices(rad):
    """vertex set from A and B squares, labelled; also checks every B-square vertex is an A-square vertex."""
    pts = {}
    for i in range(-rad, rad + 1):
        for j in range(-rad, rad + 1):
            for c in range(4):
                p = pos((i, j, c))
                pts[(round(p[0] * 1e6), round(p[1] * 1e6))] = (i, j, c)
    return pts


def build(rad):
    """true graph on cells |i|,|j| <= rad: adjacency by unit distance, ccw neighbour lists."""
    pts = all_square_vertices(rad + 2)
    # B squares: every vertex must be an existing (A-square) vertex
    for i in range(-rad, rad + 1):
        for j in range(-rad, rad + 1):
            cx, cy = LP * (i + 0.5), LP * (j + 0.5)
            for k in range(4):
                a = math.radians(30 + 90 * k)
                key = (round((cx + R * math.cos(a)) * 1e6), round((cy + R * math.sin(a)) * 1e6))
                assert key in pts, "B-square vertex is not an A-square vertex"
    verts = [v for v in pts.values() if abs(v[0]) <= rad and abs(v[1]) <= rad]
    nb = {}
    worst = 1.0
    for v in verts:
        p = pos(v)
        lst = []
        for di in (-1, 0, 1):
            for dj in (-1, 0, 1):
                for c in range(4):
                    w = (v[0] + di, v[1] + dj, c)
                    if w == v:
                        continue
                    q = pos(w)
                    dd = math.hypot(q[0] - p[0], q[1] - p[1])
                    if abs(dd - 1) < TOL:
                        lst.append((math.atan2(q[1] - p[1], q[0] - p[0]), w))
                    else:
                        worst = min(worst, abs(dd - 1))
        lst.sort()
        nb[v] = [w for _, w in lst]
    return nb, worst


def neighbours(v):
    """ccw neighbour list of any vertex via translation of the class representative."""
    i, j, c = v
    return [(i + a, j + b, cc) for (a, b, cc) in NB0[c]]


NB0 = None


def init():
    global NB0
    nb, worst = build(3)
    NB0 = [[(w[0], w[1], w[2]) for w in nb[(0, 0, c)]] for c in range(4)]
    return nb, worst


def angle(v, w):
    p, q = pos(v), pos(w)
    return math.degrees(math.atan2(q[1] - p[1], q[0] - p[0]))


def face_lengths(v):
    """size of the face whose corner at v is the ccw sector from neighbour n_k to n_{k+1}."""
    lst = neighbours(v)
    res = []
    for k in range(5):
        a, b = lst[k], lst[(k + 1) % 5]
        # traverse v -> a, then at each vertex take the clockwise-next neighbour after the one we came from
        face = [v]
        prev, cur = v, a
        while cur != v:
            face.append(cur)
            l2 = neighbours(cur)
            idx = l2.index(prev)
            prev, cur = cur, l2[(idx - 1) % 5]
            assert len(face) < 20
        # check that the face closes through b (last vertex before v is b)
        assert face[-1] == b, (v, a, b, face)
        pts = [pos(x) for x in face]
        sides = [math.hypot(pts[m][0] - pts[(m + 1) % len(pts)][0], pts[m][1] - pts[(m + 1) % len(pts)][1]) for m in range(len(pts))]
        assert all(abs(s - 1) < TOL for s in sides)
        res.append(len(face))
    return tuple(res)


def read_lat(fn):
    with open(fn) as f:
        tok = f.read().split()
    N, V = int(tok[0]), int(tok[1])
    p = 2
    cls = []
    for _ in range(V):
        x, y, d = int(tok[p]), int(tok[p + 1]), int(tok[p + 2]); p += 3
        ds = [(int(tok[p + 2 * k]), int(tok[p + 2 * k + 1])) for k in range(d)]; p += 2 * d
        cls.append((x, y, ds))
    return N, cls


class Lat:
    def __init__(self, fn):
        self.N, self.cls = read_lat(fn)
        self.cid = {(x % self.N, y % self.N): c for c, (x, y, _) in enumerate(self.cls)}
        # symmetric?
        for c, (x, y, ds) in enumerate(self.cls):
            for (dx, dy) in ds:
                c2 = self.cid[((x + dx) % self.N, (y + dy) % self.N)]
                assert (-dx, -dy) in self.cls[c2][2], "asymmetric"
        # ccw order by atan2 of the integer displacements (as arch_free does)
        self.rot = []
        for c, (x, y, ds) in enumerate(self.cls):
            angs = sorted((math.atan2(dy, dx), (dx, dy)) for dx, dy in ds)
            assert len(set(a for a, _ in angs)) == len(angs)
            self.rot.append([d for _, d in angs])

    def nb(self, P):
        x, y = P
        c = self.cid[(x % self.N, y % self.N)]
        return [(x + dx, y + dy) for dx, dy in self.rot[c]]

    def cls_of(self, P):
        return self.cid[(P[0] % self.N, P[1] % self.N)]


def isomorphism(lat, start_lat, start_true, offset, reverse, radius):
    """propagate a rotation-system map from (start_lat -> start_true) with the ccw lists aligned at an
    offset (and optionally reversed) over a BFS ball; returns the map or None on conflict."""
    phi = {start_lat: start_true}
    inv = {start_true: start_lat}
    l0 = lat.nb(start_lat)
    t0 = neighbours(start_true)
    if reverse:
        t0 = t0[::-1]
    first = {l0[k]: t0[(k + offset) % 5] for k in range(5)}
    for a, b in first.items():
        if a in phi and phi[a] != b:
            return None
        phi[a] = b; inv[b] = a
    Q = deque([start_lat] + l0)
    seen = set(Q)
    while Q:
        P = Q.popleft()
        if max(abs(P[0]), abs(P[1])) > radius:
            continue
        T = phi[P]
        ln = lat.nb(P)
        tn = neighbours(T)
        if reverse:
            tn = tn[::-1]
        # find an already mapped neighbour to fix the alignment
        known = [k for k in range(5) if ln[k] in phi]
        if not known:
            return None
        k = known[0]
        if phi[ln[k]] not in tn:
            return None
        off = (tn.index(phi[ln[k]]) - k) % 5
        for m in range(5):
            a, b = ln[m], tn[(m + off) % 5]
            if a in phi:
                if phi[a] != b:
                    return None
            else:
                if b in inv:
                    return None
                phi[a] = b; inv[b] = a
            if a not in seen:
                seen.add(a); Q.append(a)
    return phi


def main():
    fn = sys.argv[1] if len(sys.argv) > 1 else "problems/saw/src/lattices/3-3-4-3-4.lat"
    nb, worst = init()
    print(f"period L = {LP:.12f}; smallest |dist-1| over non-edge pairs in the patch: {worst:.4f}")
    # tiling checks on a patch
    types = set()
    for i in range(-2, 3):
        for j in range(-2, 3):
            for c in range(4):
                v = (i, j, c)
                lst = neighbours(v)
                assert len(lst) == 5
                for w in lst:
                    assert v in neighbours(w), "asymmetric true graph"
                gaps = tuple(round((angle(v, lst[(k + 1) % 5]) - angle(v, lst[k])) % 360, 6) for k in range(5))
                fl = face_lengths(v)
                types.add((c, gaps, fl))
    print("per class: ccw angle gaps (deg) and face sizes of the ccw sectors:")
    for t in sorted(types):
        print("  class", t[0], "gaps", t[1], "faces", t[2])
    for (c, gaps, fl) in types:
        assert all((g == 60.0 and f == 3) or (g == 90.0 and f == 4) for g, f in zip(gaps, fl))
        s = "".join(str(f) for f in fl)
        rots = ["".join(str(x) for x in (3, 3, 4, 3, 4)[k:] + (3, 3, 4, 3, 4)[:k]) for k in range(5)]
        rots += [r[::-1] for r in rots]
        assert s in rots
    print("tiling check: degree 5, unit edges, faces = unit triangles/squares, vertex type (3,3,4,3,4): OK")
    # V - E + F per primitive cell: V = 4, E = 4*5/2 = 10; faces: count triangles+squares per cell
    print("per cell: V = 4, E = 10, F = 4 triangles + 2 squares (each vertex: 3 triangle corners/3 + 2 square corners/4 -> 4*(3/3) + 4*(2/4)) = 6; V-E+F = 0")

    # translations of the true tiling: vectors between vertices that map the vertex set onto itself
    vset = {}
    for i in range(-6, 7):
        for j in range(-6, 7):
            for c in range(4):
                p = pos((i, j, c)); vset[(round(p[0] * 1e6), round(p[1] * 1e6))] = (i, j, c)
    o = pos((0, 0, 0))
    trans = []
    for i in range(-2, 3):
        for j in range(-2, 3):
            for c in range(4):
                p = pos((i, j, c)); tx, ty = p[0] - o[0], p[1] - o[1]
                ok = True
                for a in range(-3, 4):
                    for b in range(-3, 4):
                        for cc in range(4):
                            q = pos((a, b, cc))
                            key = (round((q[0] + tx) * 1e6), round((q[1] + ty) * 1e6))
                            if key not in vset:
                                ok = False
                if ok:
                    trans.append(((i, j, c), (tx / LP, ty / LP)))
    print("translations (vertex (i,j,c) reached from (0,0,0)) mapping the vertex set onto itself:",
          sorted(set((t[0][2]) for t in trans)), "-> only class", sorted(set(t[0][2] for t in trans)),
          "so the translation group is L Z^2 and the 4 classes are distinct orbits (one primitive cell)")
    assert all(t[0][2] == 0 for t in trans)
    # also: the rotation system is preserved by those translations (automatic: neighbours() is translation-equivariant)

    lat = Lat(fn)
    print(f".lat: N = {lat.N}, classes = {len(lat.cls)}, ccw displacement order per class (atan2):")
    for c in range(len(lat.cls)):
        print("  class", c, "at", lat.cls[c][:2], lat.rot[c])
    # isomorphism search: .lat class 0 representative -> true (0,0,c0), all offsets, both orientations
    s_lat = tuple(lat.cls[0][:2])
    found = []
    for c0 in range(4):
        for off in range(5):
            for rev in (False, True):
                phi = isomorphism(lat, s_lat, (0, 0, c0), off, rev, 12)
                if phi is not None:
                    found.append((c0, off, rev, phi))
    print(f"rotation-system isomorphisms found from .lat class 0 (radius 12 ball): {[(f[0], f[1], 'reversed' if f[2] else 'ccw-preserving') for f in found]}")
    assert found
    good = [f for f in found if not f[2]]
    print("orientation-preserving ones:", len(good))
    c0, off, rev, phi = good[0]
    # equivariance: phi(P + (N,0)) - phi(P) constant translation; adjacency preserved (by construction) and
    # injective (checked).  Translations of the periods:
    tv = set(); tw = set()
    for P, T in phi.items():
        Pn = (P[0] + lat.N, P[1]); Pm = (P[0], P[1] + lat.N)
        if Pn in phi:
            T2 = phi[Pn]; tv.add((T2[0] - T[0], T2[1] - T[1], T2[2] == T[2]))
        if Pm in phi:
            T2 = phi[Pm]; tw.add((T2[0] - T[0], T2[1] - T[1], T2[2] == T[2]))
    print("period (N,0) maps to cell translation(s):", tv, "; period (0,N) maps to:", tw)
    assert len(tv) == 1 and len(tw) == 1
    (a1, b1, s1), = tv; (a2, b2, s2), = tw
    assert s1 and s2
    det = a1 * b2 - a2 * b1
    print(f"det of the image of the period lattice in cell coordinates: {det} (|det| = 1: periods generate L Z^2)")
    assert abs(det) == 1
    clsmap = {}
    for c in range(len(lat.cls)):
        P = tuple(lat.cls[c][:2])
        clsmap[c] = phi[P][2]
    print(".lat class -> true class:", clsmap, "(bijective)" if sorted(clsmap.values()) == [0, 1, 2, 3] else "NOT BIJECTIVE")
    assert sorted(clsmap.values()) == [0, 1, 2, 3]
    # true ccw order vs .lat ccw order at every vertex of the ball: by construction of phi (aligned ccw lists)
    # explicitly re-check at all mapped vertices
    bad = 0; nchk = 0
    for P, T in phi.items():
        if max(abs(P[0]), abs(P[1])) > 10:
            continue
        ln = [phi.get(x) for x in lat.nb(P)]
        tn = neighbours(T)
        if None in ln:
            continue
        nchk += 1
        k = tn.index(ln[0])
        if [tn[(k + m) % 5] for m in range(5)] != ln:
            bad += 1
    print(f"ccw order equal (cyclically) at {nchk} vertices; mismatches: {bad}")
    assert bad == 0
    # the rule 0321 in geometric terms: for each class and each back edge, turn angle of each position
    print("rule 0321 in true geometry (turn angle = exit direction - incoming direction, + = left):")
    RS = "0321"
    for c in range(4):
        v = (0, 0, c)
        lst = neighbours(v)
        for bi, b in enumerate(lst):
            inc = (angle(b, v))
            row = []
            for p in range(1, 5):
                w = lst[(bi + p) % 5]
                turn = (angle(v, w) - inc + 180) % 360 - 180
                row.append(f"pos{p}:{turn:+.0f}deg rank{RS[p - 1]}")
            print(f"  class {c} back->{b}: " + ", ".join(row))
    return lat, phi, clsmap


if __name__ == "__main__":
    main()
