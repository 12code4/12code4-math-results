"""archimedean_embed.py -- integer periodic embeddings of Archimedean lattices for pt_lattice.c.

(Opus, 2026-10-15.)  For each lattice we start from the TRUE unit-edge geometry (cell basis A, vertex
positions), take edges = pairs at distance exactly 1, and map the plane by the linear map N*A^{-1}
(fractional coordinates times N), rounded to integers.  A linear map preserves straight-line planarity,
so after rounding we re-check everything on the integer embedding itself:

  * vertex classes are distinct mod N, every edge displacement is consistent (periodic graph);
  * degree of every class; no two edges of a patch cross or overlap, no vertex inside an edge;
  * faces traced from the rotation system of the integer embedding: every face is a finite polygon
    (zero net translation) and the cyclic face-size sequence around every vertex equals the
    Archimedean vertex configuration (up to rotation/reflection);
  * girth by BFS;
  * brute-force SAW counts c_n from every class equal Alm (2005) Tables 2/6/9 for small n.

Output: one spec file per lattice, src/lattices/<name>.lat, read by pt_lattice.c:
    line 1: N V            (period N, so class = (x mod N, y mod N); V vertex classes)
    then V lines: x y deg dx1 dy1 dx2 dy2 ...   (0 <= x, y < N; edges as integer displacements)
Usage: python archimedean_embed.py [--write]      (PC: < 30 s)
"""
import math
import sys
import os
import itertools
import numpy as np

S3 = math.sqrt(3.0)
S2 = math.sqrt(2.0)

# --- Alm 2005 (U.U.D.M. Report 2004:52), Tables 2, 6, 9: c_n, n = 1.. (PRIMARY, read in full)
ALM = {
    "3.12.12": [3, 6, 10, 18, 32, 56, 100, 176, 312, 552, 976, 1724, 3018, 5240, 9078, 15780, 27502, 47952,
                83602, 145700, 253666, 440696, 763624, 1321176],
    "4.6.12": [3, 6, 12, 22, 42, 78, 146, 264, 490, 894, 1646, 3012, 5528, 10086, 18476, 33648, 61472, 111702,
               203552, 368872, 670538, 1213118, 2201208, 3980380],
    "4.8.8": [3, 6, 12, 22, 42, 80, 152, 284, 536, 988, 1848, 3412, 6352, 11724, 21718, 39952, 73808, 135668,
              250188, 459172, 844888, 1548608, 2845186, 5211548],
    "3.6.3.6": [4, 12, 32, 88, 240, 652, 1744, 4616, 12208, 32328, 85408, 224640, 589024, 1542944, 4039256,
                10560552, 27567488, 71878068, 187262944, 487526944],
    "3.4.6.4": [4, 12, 34, 94, 252, 680, 1826, 4858, 12928, 34226, 90298, 237710, 624318, 1637370, 4289652,
                11226044, 29347138, 76636640, 199927120, 521101204],
    "3.3.3.3.6": [5, 20, 72, 252, 874, 3016, 10372, 35538, 121284, 412242, 1395976, 4713356, 15882524,
                  53452630, 179732292, 603784384],
    "3.3.3.4.4": [5, 20, 74, 266, 948, 3344, 11724, 40850, 141766, 490316, 1691252, 5820270, 19991578,
                  68550952, 234711768, 802581256],
    "3.3.4.3.4": [5, 20, 74, 270, 970, 3440, 12148, 42652, 149100, 519520, 1805228, 6257724, 21649360,
                  74771232, 257853108, 888050112],
}
# honeycomb c_n (OEIS A001668: 3, 6, 12, 24, 48, 90, 174, 336, 648, 1218, 2328, 4416, 8388, 15780, ...)
ALM["6.6.6"] = [3, 6, 12, 24, 48, 90, 174, 336, 648, 1218, 2328, 4416, 8388, 15780, 29892, 56268]


def hexring(c, r, a0):
    return [(c[0] + r * math.cos(a0 + k * math.pi / 3), c[1] + r * math.sin(a0 + k * math.pi / 3)) for k in range(6)]


def geom(name):
    """True unit-edge geometry: returns (A rows = basis vectors, list of vertex positions)."""
    if name == "6.6.6":
        A = [(S3, 0.0), (S3 / 2, 1.5)]
        V = [(0.0, 0.0), (0.0, 1.0)]
    elif name == "3.12.12":                      # honeycomb, each vertex -> triangle
        L = 1 + 2 / S3; t = 1 / S3
        A = [(L * S3, 0.0), (L * S3 / 2, L * 1.5)]
        h0, h1 = (0.0, 0.0), (0.0, L)
        d0 = [(0, 1), (-S3 / 2, -0.5), (S3 / 2, -0.5)]
        V = [(h0[0] + t * u[0], h0[1] + t * u[1]) for u in d0] + [(h1[0] - t * u[0], h1[1] - t * u[1]) for u in d0]
    elif name == "4.6.12":                       # honeycomb, vertex -> hexagon, bond -> square
        L = 1 + S3
        A = [(L * S3, 0.0), (L * S3 / 2, L * 1.5)]
        V = hexring((0.0, 0.0), 1.0, 0.0) + hexring((0.0, L), 1.0, 0.0)
    elif name == "4.8.8":
        a = 1 + S2; s = S2 / 2
        A = [(a, 0.0), (0.0, a)]
        V = [(s, 0.0), (0.0, s), (-s, 0.0), (0.0, -s)]
    elif name == "3.6.3.6":
        A = [(2.0, 0.0), (1.0, S3)]
        V = [(1.0, 0.0), (0.5, S3 / 2), (1.5, S3 / 2)]
    elif name == "3.4.6.4":
        D = 1 + S3
        A = [(D * S3 / 2, D * 0.5), (0.0, D)]
        V = hexring((0.0, 0.0), 1.0, 0.0)
    elif name == "3.3.3.4.4":
        A = [(1.0, 0.0), (0.5, 1 + S3 / 2)]
        V = [(0.0, 0.0), (0.0, 1.0)]
    elif name == "3.3.4.3.4":                    # snub square: squares rotated +-15 deg, a = 2 cos 15
        phi = math.radians(15.0); a = 2 * math.cos(phi); r = 1 / S2
        A = [(a, 0.0), (0.0, a)]
        V = [(r * math.cos(math.pi / 4 + phi + k * math.pi / 2), r * math.sin(math.pi / 4 + phi + k * math.pi / 2))
             for k in range(4)]
        # the second square (centre (a/2, a/2), rotated -phi) shares its vertices with translates of these
    elif name == "3.3.3.3.6":                    # snub hexagonal: hexagons on a triangular lattice of side sqrt 7
        D = math.sqrt(7.0); al = math.atan(S3 / 5)   # rotation of the hexagon w.r.t. the lattice
        A = [(D, 0.0), (D / 2, D * S3 / 2)]
        V = hexring((0.0, 0.0), 1.0, al)
    else:
        raise ValueError(name)
    return A, V


def unit_edges(A, V, tol=1e-9):
    A = np.array(A); E = []
    for i, p in enumerate(V):
        for j, q in enumerate(V):
            for u, v in itertools.product(range(-3, 4), repeat=2):
                d = np.array(q) + u * A[0] + v * A[1] - np.array(p)
                n = np.hypot(*d)
                if abs(n - 1) < tol:
                    E.append((i, j, u, v))
                elif 0.05 < n < 1 - tol and not (i == j and u == 0 and v == 0):
                    raise RuntimeError("short non-edge %g" % n)
                elif 1 + tol < n < 1.05:
                    raise RuntimeError("near-unit non-edge %g" % n)
    return E


def integer_embedding(A, V, N):
    Ai = np.linalg.inv(np.array(A).T)             # p = A^T f
    F = [Ai @ np.array(p) for p in V]
    X = [(int(round(N * f[0])), int(round(N * f[1]))) for f in F]
    return F, X


def build(name, N):
    A, V = geom(name)
    E = unit_edges(A, V)
    F, X = integer_embedding(A, V, N)
    cls = {}
    for i, (x, y) in enumerate(X):
        c = (x % N, y % N)
        if c in cls:
            raise RuntimeError("class collision")
        cls[c] = i
    nb = [[] for _ in V]
    for (i, j, u, v) in E:
        d = (X[j][0] + N * u - X[i][0], X[j][1] + N * v - X[i][1])
        if d == (0, 0) or d in nb[i]:
            raise RuntimeError("degenerate edge")
        nb[i].append(d)
    rep = [(x % N, y % N) for (x, y) in X]
    return rep, nb


class Lat:
    def __init__(self, N, rep, nb):
        self.N, self.rep, self.nb = N, rep, nb
        self.cls = {c: i for i, c in enumerate(rep)}

    def ci(self, x, y):
        return self.cls.get((x % self.N, y % self.N))

    def nbrs(self, x, y):
        c = self.ci(x, y)
        return [(x + dx, y + dy) for (dx, dy) in self.nb[c]]


def seg_cross(p1, p2, p3, p4):
    def orient(a, b, c):
        v = (b[0] - a[0]) * (c[1] - a[1]) - (b[1] - a[1]) * (c[0] - a[0])
        return (v > 0) - (v < 0)
    def onseg(a, b, c):    # c on closed segment ab (given collinear)
        return min(a[0], b[0]) <= c[0] <= max(a[0], b[0]) and min(a[1], b[1]) <= c[1] <= max(a[1], b[1])
    shared = {p1, p2} & {p3, p4}
    o1, o2, o3, o4 = orient(p1, p2, p3), orient(p1, p2, p4), orient(p3, p4, p1), orient(p3, p4, p2)
    if shared:
        if len(shared) == 2:
            return True    # duplicate edge
        # adjacent edges: bad only if collinear overlapping
        s = shared.pop(); a = p2 if p1 == s else p1; b = p4 if p3 == s else p3
        if orient(s, a, b) == 0 and (a[0] - s[0]) * (b[0] - s[0]) + (a[1] - s[1]) * (b[1] - s[1]) > 0:
            return True
        return False
    if o1 != o2 and o3 != o4:
        return True
    if o1 == 0 and onseg(p1, p2, p3): return True
    if o2 == 0 and onseg(p1, p2, p4): return True
    if o3 == 0 and onseg(p3, p4, p1): return True
    if o4 == 0 and onseg(p3, p4, p2): return True
    return False


def check(lat, R=2):
    N = lat.N
    pts = [(c[0] + N * u, c[1] + N * v) for c in lat.rep for u in range(-R, R + 1) for v in range(-R, R + 1)]
    segs = set()
    for p in pts:
        for q in lat.nbrs(*p):
            segs.add((min(p, q), max(p, q)))
    segs = list(segs)
    # planarity on a patch
    bad = 0
    for a in range(len(segs)):
        for b in range(a + 1, len(segs)):
            if seg_cross(segs[a][0], segs[a][1], segs[b][0], segs[b][1]):
                bad += 1
    allpts = set(pts)
    for (p, q) in segs:      # no lattice vertex strictly inside an edge
        for r in allpts:
            if r in (p, q):
                continue
            if (q[0] - p[0]) * (r[1] - p[1]) - (q[1] - p[1]) * (r[0] - p[0]) == 0 and \
               min(p[0], q[0]) <= r[0] <= max(p[0], q[0]) and min(p[1], q[1]) <= r[1] <= max(p[1], q[1]):
                bad += 1
    # rotation system (counter-clockwise order of edge directions)
    rot = [sorted(range(len(nb)), key=lambda j, nb=nb: math.atan2(nb[j][1], nb[j][0])) for nb in lat.nb]
    # face tracing on darts (class, edge index); translation tracked
    faces_at = [[None] * len(nb) for nb in lat.nb]     # face size to the left of dart
    for c0 in range(len(lat.rep)):
        for e0 in range(len(lat.nb[c0])):
            if faces_at[c0][e0] is not None:
                continue
            x, y = lat.rep[c0]; c, e = c0, e0; size = 0; darts = []
            while True:
                darts.append((c, e))
                dx, dy = lat.nb[c][e]
                x, y = x + dx, y + dy; c = lat.ci(x, y); size += 1
                back = lat.nb[c].index((-dx, -dy))
                k = rot[c].index(back)
                e = rot[c][(k - 1) % len(rot[c])]          # next edge clockwise from the reverse edge
                if (c, e) == (c0, e0):
                    break
                if size > 100:
                    raise RuntimeError("infinite face")
            if (x, y) != lat.rep[c0]:
                raise RuntimeError("face with net translation")
            for (cc, ee) in darts:
                faces_at[cc][ee] = size
    configs = []
    for c in range(len(lat.rep)):
        seq = [faces_at[c][j] for j in rot[c]]          # face between consecutive edges (ccw)
        configs.append(canon(seq))
    # girth by BFS from each class
    g = 10 ** 9
    for c in range(len(lat.rep)):
        s = lat.rep[c]; dist = {s: 0}; par = {s: None}; q = [s]
        for p in q:
            for r in lat.nbrs(*p):
                if r not in dist:
                    dist[r] = dist[p] + 1; par[r] = p; q.append(r)
                elif par[p] != r:
                    g = min(g, dist[p] + dist[r] + 1)
            if dist[p] > 8:
                break
    return bad, configs, g


def canon(seq):
    n = len(seq); cands = []
    for s in (seq, seq[::-1]):
        for k in range(n):
            cands.append(tuple(s[k:] + s[:k]))
    return ".".join(map(str, min(cands)))


def saw_counts(lat, nmax):
    res = []
    for c in range(len(lat.rep)):
        cnt = [0] * (nmax + 1)
        start = lat.rep[c]; path = {start}
        def dfs(p, n):
            cnt[n] += 1
            if n == nmax:
                return
            for q in lat.nbrs(*p):
                if q not in path:
                    path.add(q); dfs(q, n + 1); path.discard(q)
        dfs(start, 0)
        res.append(cnt[1:])
    return res


NAMES = ["6.6.6", "3.12.12", "4.8.8", "4.6.12", "3.6.3.6", "3.4.6.4", "3.3.3.4.4", "3.3.4.3.4", "3.3.3.3.6"]
FILE = {"6.6.6": "honeycomb", "3.12.12": "3-12-12", "4.8.8": "4-8-8", "4.6.12": "4-6-12", "3.6.3.6": "kagome36",
        "3.4.6.4": "3-4-6-4", "3.3.3.4.4": "3-3-3-4-4", "3.3.4.3.4": "3-3-4-3-4", "3.3.3.3.6": "3-3-3-3-6"}


def check_output(path):
    """Compare every brute-force c_n printed by pt_lattice (validation mode) with Alm's tables."""
    import re
    byfile = {v: k for k, v in FILE.items()}
    lat = None; nchk = 0; bad = 0
    for line in open(path, encoding="utf-8", errors="replace"):
        m = re.match(r"lattice \S*/([\w-]+)\.lat ", line)
        if m:
            lat = byfile.get(m.group(1)); continue
        if line.startswith("lattice "):
            lat = None; continue
        m = re.match(r"class (\d+): n a_n c_n:(.*?)  ", line)
        if m and lat:
            for n, a, c in re.findall(r" (\d+):(\d+)/(\d+)", m.group(2)):
                n, c = int(n), int(c)
                if n <= len(ALM[lat]):
                    nchk += 1
                    if ALM[lat][n - 1] != c:
                        bad += 1; print("MISMATCH", lat, "class", m.group(1), "n", n, c, ALM[lat][n - 1])
    print("%s: %d brute-force c_n compared with Alm 2005 / A001668, %d mismatches" % (path, nchk, bad))


def main():
    if "--alm" in sys.argv:
        check_output(sys.argv[sys.argv.index("--alm") + 1]); return
    write = "--write" in sys.argv
    outdir = os.path.join(os.path.dirname(os.path.abspath(__file__)), "lattices")
    for name in NAMES:
        A, V = geom(name)
        deg = len(unit_edges(A, V)) // len(V)
        for N in range(2, 17):
            try:
                rep, nb = build(name, N)
            except RuntimeError:
                continue
            lat = Lat(N, rep, nb)
            try:
                bad, configs, g = check(lat)
            except RuntimeError:
                continue
            if bad == 0 and all(cf == canon([int(t) for t in name.split(".")]) for cf in configs):
                break
        else:
            print(name, "NO EMBEDDING FOUND"); continue
        nmax = {3: 14, 4: 11, 5: 9}[deg]
        cn = saw_counts(lat, nmax)
        ok = all(row == ALM[name][:nmax] for row in cn)
        dirs = sorted({d for nb_ in lat.nb for d in nb_})
        print("%-10s N=%2d classes=%2d deg=%d girth=%d dirs=%2d config=%s planar_patch_ok=%s  c_n(n<=%d) == ref: %s"
              % (name, N, len(rep), deg, g, len(dirs), configs[0], bad == 0, nmax, ok))
        print("           c_n:", cn[0])
        if write:
            os.makedirs(outdir, exist_ok=True)
            with open(os.path.join(outdir, FILE[name] + ".lat"), "w") as f:
                f.write("%d %d\n" % (N, len(rep)))
                for (x, y), nb_ in zip(rep, nb):
                    f.write("%d %d %d %s\n" % (x, y, len(nb_), " ".join("%d %d" % d for d in nb_)))


if __name__ == "__main__":
    main()
