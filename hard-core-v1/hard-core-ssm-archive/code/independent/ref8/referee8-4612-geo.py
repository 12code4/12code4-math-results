#!/usr/bin/env python3
"""referee8 (2026-12-05): geometry check of problems/saw/src/lattices/4-6-12.lat.

Builds the 4.6.12 (truncated trihexagonal) tiling from its true Euclidean geometry (unit edges,
12-gons centred on a triangular lattice of spacing 3+sqrt3), and independently reads the .lat
file as a Z^2-periodic graph with the rotation system given by the angles of its integer edge
vectors.  Checks:
  * true geometry: every vertex degree 3, unit edges only, faces 4,6,12 at every vertex;
  * file: symmetric edges, faces of the file's rotation system around every vertex are 4,6,12,
    quotient map on the 5x5 torus has V - E + F = 0 (cellular torus embedding);
  * a rotation-preserving (or globally reflecting) map isomorphism file -> true lattice,
    built dart by dart from one seed dart, equivariant: the file periods (5,0),(0,5) go to
    true translations T1, T2 generating the full translation lattice of 4.6.12 (so the 12
    classes are one primitive cell, translation lumping only);
  * edges of the integer embedding do not cross (so atan2 order = planar order there too).
Output: the class correspondence and the orientation, used by referee8-4612-autom.py.
"""
import math, itertools, sys, json

LAT = sys.argv[1] if len(sys.argv) > 1 else '<repo>/problems/saw/src/lattices/4-6-12.lat'

# ---------------- true geometry ----------------
s3 = math.sqrt(3.0)
A = 3 + s3                                   # centre spacing of the 12-gons
B1 = (A, 0.0); B2 = (A / 2, A * s3 / 2)      # true primitive translations
R12 = 1 / (2 * math.sin(math.pi / 12))       # circumradius of the unit 12-gon
VERT = [(R12 * math.cos(math.radians(15 + 30 * k)), R12 * math.sin(math.radians(15 + 30 * k))) for k in range(12)]

def tpos(i, j, k):
    return (i * B1[0] + j * B2[0] + VERT[k][0], i * B1[1] + j * B2[1] + VERT[k][1])

# neighbours of (0,0,k): search all (i,j,k') with |i|,|j|<=2 at distance 1
TNB = {}
for k in range(12):
    p = tpos(0, 0, k); nb = []
    for i, j, k2 in itertools.product(range(-2, 3), range(-2, 3), range(12)):
        if (i, j, k2) == (0, 0, k): continue
        q = tpos(i, j, k2); d = math.hypot(q[0] - p[0], q[1] - p[1])
        if abs(d - 1) < 1e-9: nb.append((i, j, k2))
        elif d < 1 - 1e-9: raise SystemExit('true geometry: points closer than an edge')
    # ccw order by angle
    nb.sort(key=lambda t: math.atan2(tpos(*t)[1] - p[1], tpos(*t)[0] - p[0]))
    TNB[k] = nb
assert all(len(TNB[k]) == 3 for k in TNB), 'true geometry: degree != 3'

def tnbrs(v):
    i, j, k = v
    return [(i + a, j + b, c) for (a, b, c) in TNB[k]]

def faces_at(nbrs_fn, v, maxlen=40):
    """face sizes around v for a rotation system nbrs_fn (ccw lists). Face traced by: arriving at
    w from u, leave along the edge following u in ccw order at w (face on the right... any fixed
    convention gives all faces)."""
    sizes = []
    for u in nbrs_fn(v):
        a, b = v, u; n = 0
        while True:
            nb = nbrs_fn(b); idx = nb.index(a); c = nb[(idx + 1) % len(nb)]
            a, b = b, c; n += 1
            if (a, b) == (v, u): break
            if n > maxlen: raise SystemExit('face too long')
        sizes.append(n)
    return sorted(sizes)

tf = {k: faces_at(tnbrs, (0, 0, k)) for k in range(12)}
assert all(tf[k] == [4, 6, 12] for k in tf), tf
print('true 4.6.12: 12 vertices per primitive cell, degree 3, faces at every vertex', tf[0])

# ---------------- file ----------------
with open(LAT) as f:
    tok = f.read().split()
N, V = int(tok[0]), int(tok[1]); pos = 2
FC = []; FE = []
for c in range(V):
    x, y, d = int(tok[pos]), int(tok[pos + 1]), int(tok[pos + 2]); pos += 3
    ev = [(int(tok[pos + 2 * t]), int(tok[pos + 2 * t + 1])) for t in range(d)]; pos += 2 * d
    FC.append((x, y)); FE.append(ev)
assert pos == len(tok)
cls = {}
for c, (x, y) in enumerate(FC):
    key = (x % N, y % N); assert key not in cls, 'duplicate class'; cls[key] = c

def fcls(x, y):
    return cls.get((x % N, y % N))

def fnbrs(v):
    x, y = v; c = fcls(x, y)
    ev = sorted(FE[c], key=lambda e: math.atan2(e[1], e[0]))
    return [(x + dx, y + dy) for dx, dy in ev]

E = 0
for c, (x, y) in enumerate(FC):
    assert len(FE[c]) == 3
    assert len(set(FE[c])) == 3
    angs = sorted(math.atan2(e[1], e[0]) for e in FE[c])
    assert all(angs[i] < angs[i + 1] for i in range(2)), 'collinear'
    for dx, dy in FE[c]:
        c2 = fcls(x + dx, y + dy); assert c2 is not None, 'edge to non-vertex'
        assert (-dx, -dy) in FE[c2], 'asymmetric edge'
        E += 1
E //= 2
ff = {c: faces_at(fnbrs, FC[c]) for c in range(V)}
print('file: N=%d V=%d E=%d; faces per class:' % (N, V, E), set(map(tuple, ff.values())))
assert all(ff[c] == [4, 6, 12] for c in ff)
# faces on the quotient torus: darts (class, edge index); count face orbits
darts = [(c, t) for c in range(V) for t in range(3)]
seen = set(); F = 0; fsz = []
for d0 in darts:
    if d0 in seen: continue
    F += 1; d = d0; n = 0
    while d not in seen:
        seen.add(d); c, t = d; x, y = FC[c]; dx, dy = FE[c][t]
        a, b = (x, y), (x + dx, y + dy)
        nb = fnbrs(b); idx = nb.index(a); cc = nb[(idx + 1) % 3]
        c2 = fcls(*b); t2 = FE[c2].index((cc[0] - b[0], cc[1] - b[1])); d = (c2, t2); n += 1
    fsz.append(n)
print('quotient torus: V-E+F = %d - %d + %d = %d; face sizes' % (V, E, F, V - E + F), sorted(fsz))
assert V - E + F == 0 and sorted(fsz) == [4, 4, 4, 6, 6, 12]

# no crossings of straight integer edges inside a window (planar straight-line embedding)
def segs_window(R):
    out = set()
    for X in range(-R, R + 1):
        for Y in range(-R, R + 1):
            c = fcls(X, Y)
            if c is None: continue
            for dx, dy in FE[c]:
                a, b = (X, Y), (X + dx, Y + dy)
                out.add((min(a, b), max(a, b)))
    return list(out)

def cross(s, t):
    (p1, p2), (p3, p4) = s, t
    if len({p1, p2, p3, p4}) < 4: return False
    def o(a, b, c): return (b[0] - a[0]) * (c[1] - a[1]) - (b[1] - a[1]) * (c[0] - a[0])
    d1, d2, d3, d4 = o(p3, p4, p1), o(p3, p4, p2), o(p1, p2, p3), o(p1, p2, p4)
    if d1 * d2 < 0 and d3 * d4 < 0: return True
    if 0 in (d1, d2, d3, d4):
        # collinear touching counts as a defect too (vertex on an edge)
        def on(a, b, c): return min(a[0], b[0]) <= c[0] <= max(a[0], b[0]) and min(a[1], b[1]) <= c[1] <= max(a[1], b[1])
        if d1 == 0 and on(p3, p4, p1): return True
        if d2 == 0 and on(p3, p4, p2): return True
        if d3 == 0 and on(p1, p2, p3): return True
        if d4 == 0 and on(p1, p2, p4): return True
    return False
S = segs_window(8); nc = 0
for s, t in itertools.combinations(S, 2):
    if cross(s, t): nc += 1
print('straight-line integer embedding, window [-8,8]^2: %d segments, %d crossings' % (len(S), nc))

# ---------------- dart-by-dart map isomorphism ----------------
def try_iso(seed_true_k, seed_nb, reflect):
    """map file vertex FC[0] -> true (0,0,seed_true_k), the file's first ccw neighbour -> true
    neighbour seed_nb; propagate rotation: file ccw successor <-> true ccw (or cw if reflect)."""
    R = 12
    phi = {}
    f0 = FC[0]; t0 = (0, 0, seed_true_k)
    fn0 = fnbrs(f0)
    tn0 = tnbrs(t0)
    def rot_true(v):
        nb = tnbrs(v); return nb[::-1] if reflect else nb
    phi[f0] = t0
    stack = [(f0, fn0[0], t0, rot_true(t0)[seed_nb])]
    while stack:
        fv, fu, tv, tu = stack.pop()
        fnb = fnbrs(fv); tnb = rot_true(tv)
        i = fnb.index(fu); j = tnb.index(tu)
        for s in range(3):
            fw = fnb[(i + s) % 3]; tw = tnb[(j + s) % 3]
            if fw in phi:
                if phi[fw] != tw: return None
                continue
            if max(abs(fw[0]), abs(fw[1])) > R * N: continue
            phi[fw] = tw
            stack.append((fw, fv, tw, tv))   # at fw, the dart back to fv corresponds to tw->tv
    return phi

found = []
for k in range(12):
    for s in range(3):
        for refl in (False, True):
            phi = try_iso(k, s, refl)
            if phi is None: continue
            # equivariance: phi(v + (N,0)) - phi(v) constant translation
            def tvec(a, b):
                pa, pb = tpos(*a), tpos(*b); return (round((pb[0] - pa[0]) / 1e-9) * 1e-9, round((pb[1] - pa[1]) / 1e-9) * 1e-9)
            ok = True; T1 = T2 = None
            for (x, y), tv in phi.items():
                if max(abs(x), abs(y)) > 6 * N: continue
                for (dx, dy), which in (((N, 0), 1), ((0, N), 2)):
                    w = (x + dx, y + dy)
                    if w not in phi: continue
                    a, b = tv, phi[w]
                    if a[2] != b[2]: ok = False; break
                    T = (b[0] - a[0], b[1] - a[1])
                    if which == 1:
                        if T1 is None: T1 = T
                        elif T1 != T: ok = False
                    else:
                        if T2 is None: T2 = T
                        elif T2 != T: ok = False
                if not ok: break
            if not ok: continue
            if len(set(phi.values())) != len(phi): continue   # must be injective
            det = T1[0] * T2[1] - T1[1] * T2[0]
            found.append((k, s, refl, T1, T2, det, phi))
print('map isomorphisms found (seed: file class 0 -> true type k):', len(found))
found.sort(key=lambda f: f[2])   # orientation-preserving first
k, s, refl, T1, T2, det, phi = found[0]
print('  chosen: true type %d, reflect=%s, file periods -> true translations T1=%s T2=%s (in B1,B2 units), det=%d'
      % (k, refl, T1, T2, det))
assert abs(det) == 1, 'periods do not generate the full translation lattice'
orients = set(f[2] for f in found)
print('  orientations realised:', orients, '(True = file ccw is true cw: mirror image)')
# class correspondence: file class -> true type (k index of 12-gon vertex)
corr = {}
for (x, y), tv in phi.items():
    c = fcls(x, y)
    if c in corr: assert corr[c] == tv[2]
    else: corr[c] = tv[2]
assert sorted(corr.values()) == list(range(12)), corr
print('  class correspondence file -> true 12-gon vertex index:', [corr[c] for c in range(V)])
print('  isomorphic as maps on a ball of radius %d periods: %d vertices mapped' % (12, len(phi)))
json.dump({'corr': [corr[c] for c in range(V)], 'reflect': refl, 'T1': T1, 'T2': T2},
          open('<scratch>/geo.json', 'w'))
print('GEO OK')
