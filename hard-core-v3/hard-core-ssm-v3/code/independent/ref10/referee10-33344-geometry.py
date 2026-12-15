#!/usr/bin/env python3
"""referee10 (2026-12-05), 3^3.4^2 lattice: geometry and rule checks, written from scratch.

1. Builds the elongated triangular tiling from its true geometry: horizontal rows of unit-spaced
   vertices; rows 2m and 2m+1 joined by unit squares (vertical edges), rows 2m+1 and 2m+2 joined by
   equilateral triangles (offset 1/2).  Edges = pairs at Euclidean distance 1 (exact, using
   coordinates (u = 2X integer, row) and heights in Q(sqrt3) compared symbolically).
2. Faces traced from the true rotation system; checks every face is a unit square or an
   equilateral triangle and the cyclic face sequence at every vertex is (3,3,3,4,4).
3. Reads problems/saw/src/lattices/3-3-3-4-4.lat, maps (x,y) -> (u,row) with u = x + floor((y+1)/2),
   row = y, and checks on a large patch: bijection on vertices, edges <-> edges, the ccw rotation
   (atan2 in the .lat drawing) equals the ccw rotation in the true geometry, period shifts (2,0),(0,2)
   are translations of the true tiling, and the 2 classes are a primitive cell (no translation of the
   tiling maps class 0 to class 1, and the translation lattice is exactly <(2,0),(0,2)>).
4. Rule 0321: total order (permutation), positions 1..4 ccw after the back edge; prints the
   geometric meaning for every (class, back edge).
"""
import math, sys
from fractions import Fraction

S3 = math.sqrt(3.0)
LAT = sys.argv[1] if len(sys.argv) > 1 else "<repo>/problems/saw/src/lattices/3-3-3-4-4.lat"

# ---------- true geometry: vertex (u,r), u integer, u = 2X ----------
# row r: X positions are k + off(r)/2 where off(r) = floor(r/2) mod 2 -> u has parity off(r)
def off(r): return (r // 2) % 2
def is_vertex(u, r): return (u - off(r)) % 2 == 0
def height(r):  # returns (a, b) meaning a + b*sqrt3/2
    m, e = divmod(r, 2)   # rows 2m: m*(1+sqrt3/2); 2m+1: +1
    return (m + e, m)
def hval(r): a, b = height(r); return a + b * S3 / 2
def true_nbrs(u, r):
    """all vertices at Euclidean distance exactly 1 (checked symbolically)"""
    out = []
    for dr in (-1, 0, 1):
        for du in range(-4, 5):
            if dr == 0 and du == 0: continue
            v = (u + du, r + dr)
            if not is_vertex(*v): continue
            # squared distance = (du/2)^2 + (h(r+dr)-h(r))^2, h = a + b*sqrt3/2
            a0, b0 = height(r); a1, b1 = height(r + dr)
            da, db = a1 - a0, b1 - b0          # dh = da + db*sqrt3/2
            # dh^2 = da^2 + 3 db^2/4 + da*db*sqrt3 ; need rational part + sqrt3 part
            rat = Fraction(du * du, 4) + da * da + Fraction(3 * db * db, 4)
            irr = da * db
            if irr == 0 and rat == 1: out.append(v)
    return out
def ang(u0, r0, u1, r1): return math.atan2(hval(r1) - hval(r0), (u1 - u0) / 2)
def ccw(u, r):
    nb = true_nbrs(u, r)
    return sorted(nb, key=lambda v: ang(u, r, v[0], v[1]))

R = 14
TV = [(u, r) for r in range(-R, R + 1) for u in range(-2 * R, 2 * R + 1) if is_vertex(u, r)]
ok = True
for v in TV:
    if len(true_nbrs(*v)) != 5: ok = False
print("true tiling: every vertex has degree 5:", ok)

# faces from rotation system: next dart after (a->b) is (b->c), c = predecessor of a in ccw(b)
# (face on the left when turning) -- we trace each face to the right of the dart consistently
def next_dart(a, b):
    L = ccw(*b); i = L.index(a); return (b, L[(i - 1) % len(L)])
def face(a, b):
    f = [a]; d = (a, b)
    while True:
        d = next_dart(*d)
        if d == (a, b): return f
        f.append(d[0])
        if len(f) > 20: return None
def is_unit_square(f):
    if len(f) != 4: return False
    P = [(x[0] / 2, hval(x[1])) for x in f]
    for i in range(4):
        a, b, c = P[i], P[(i + 1) % 4], P[(i + 2) % 4]
        if abs(math.dist(a, b) - 1) > 1e-12: return False
        if abs((b[0] - a[0]) * (c[0] - b[0]) + (b[1] - a[1]) * (c[1] - b[1])) > 1e-12: return False
    return True
def is_eq_tri(f):
    if len(f) != 3: return False
    P = [(x[0] / 2, hval(x[1])) for x in f]
    return all(abs(math.dist(P[i], P[(i + 1) % 3]) - 1) < 1e-12 for i in range(3))
vt_ok = True; faces_ok = True; seqs = set()
for v in TV:
    if abs(v[1]) > R - 3 or abs(v[0]) > 2 * R - 6: continue
    L = ccw(*v); seq = []
    for w in L:
        f = face(v, w)
        if f is None: faces_ok = False; continue
        if not (is_unit_square(f) or is_eq_tri(f)): faces_ok = False
        seq.append(len(f))
    # cyclic class of seq
    rots = [tuple(seq[i:] + seq[:i]) for i in range(len(seq))]
    rots += [tuple(reversed(x)) for x in rots]
    seqs.add(min(rots))
    if (3, 3, 3, 4, 4) not in rots: vt_ok = False
print("true tiling faces: all unit squares / equilateral triangles:", faces_ok)
print("vertex types (canonical cyclic):", seqs, "-> all (3,3,3,4,4):", vt_ok)

# ---------- .lat file ----------
with open(LAT) as fh: tok = fh.read().split()
N, V = int(tok[0]), int(tok[1]); p = 2; cls = []
for c in range(V):
    x, y, d = int(tok[p]), int(tok[p + 1]), int(tok[p + 2]); p += 3
    E = [(int(tok[p + 2 * k]), int(tok[p + 2 * k + 1])) for k in range(d)]; p += 2 * d
    cls.append((x % N, y % N, E))
print("lat: N=%d V=%d" % (N, V), [(c[0], c[1], c[2]) for c in cls])
def lclass(x, y):
    for i, c in enumerate(cls):
        if (x - c[0]) % N == 0 and (y - c[1]) % N == 0: return i
    return None
def lnbrs(x, y):
    c = lclass(x, y); return [(x + dx, y + dy) for dx, dy in cls[c][2]]
def lccw(x, y):
    c = lclass(x, y); return [(x + dx, y + dy) for dx, dy in sorted(cls[c][2], key=lambda e: math.atan2(e[1], e[0]))]
def phi(x, y): return (x + (y + 1) // 2, y)
RL = 12
LV = [(x, y) for y in range(-RL, RL + 1) for x in range(-3 * RL, 3 * RL + 1) if lclass(x, y) is not None]
img = [phi(*v) for v in LV]
print("phi injective on patch:", len(set(img)) == len(img), " images are true vertices:", all(is_vertex(*w) for w in img))
# surjective onto a window
inv = {phi(*v): v for v in LV}
win = [(u, r) for (u, r) in TV if abs(r) <= RL - 1 and abs(u) <= 2 * RL]
print("phi onto window of true vertices:", all(w in inv for w in win))
e_ok = True; rot_ok = True
for v in LV:
    if abs(v[1]) > RL - 2 or abs(v[0]) > 3 * RL - 6: continue
    a = sorted(phi(*w) for w in lnbrs(*v)); b = sorted(true_nbrs(*phi(*v)))
    if a != b: e_ok = False
    lr = [phi(*w) for w in lccw(*v)]; tr = ccw(*phi(*v))
    i = tr.index(lr[0])
    if tr[i:] + tr[:i] != lr: rot_ok = False
print("phi maps .lat neighbourhoods onto true neighbourhoods:", e_ok)
print("ccw rotation (.lat atan2) == true rotation (cyclically):", rot_ok)
# translations of the true tiling that preserve it: t=(du,dr) maps vertices to vertices and edges to edges
def is_translation(du, dr):
    for v in TV:
        if abs(v[1]) > R - 4 or abs(v[0]) > 2 * R - 8: continue
        w = (v[0] + du, v[1] + dr)
        if not is_vertex(*w): return False
        A = sorted((x[0] + du, x[1] + dr) for x in true_nbrs(*v)); B = sorted(true_nbrs(*w))
        if A != B: return False
    return True
# period shifts of .lat in true coords: (x,y)->(x+2,y) is u+2 ; (x,y)->(x,y+2) is u+1, r+2
print("lat shift (2,0) -> true translation (2,0):", is_translation(2, 0))
print("lat shift (0,2) -> true translation (1,2):", is_translation(1, 2),
      " phi(0,2)-phi(0,0) =", (phi(0, 2)[0] - phi(0, 0)[0], 2))
T = [(du, dr) for dr in range(-3, 4) for du in range(-5, 6) if (du, dr) != (0, 0) and is_translation(du, dr)]
print("all true translations with |dr|<=3, |du|<=5:", T)
# lattice generated by (2,0),(1,2): (du,dr) with dr even and du - dr/2 even
gen_ok = all(dr % 2 == 0 and (du - dr // 2) % 2 == 0 for du, dr in T) and (2, 0) in T and (1, 2) in T
print("translation group == <(2,0),(1,2)> (index-2 cell: 2 vertices per primitive cell):", gen_ok)

# ---------- rule 0321 ----------
RS = "0321"
print("rank string", RS, "is a permutation of 0..3:", sorted(RS) == list("0123"))
names = {}
for c, (cx, cy, E) in enumerate(cls):
    rot = sorted(E, key=lambda e: math.atan2(e[1], e[0]))
    for b in rot:                       # back edge (direction to previous vertex)
        i = rot.index(b)
        outs = [rot[(i + k) % 5] for k in range(1, 5)]
        desc = []
        for k, e in enumerate(outs):
            # describe in true geometry: turning angle relative to straight continuation
            v0 = phi(cx, cy); vb = phi(cx + b[0], cy + b[1]); ve = phi(cx + e[0], cy + e[1])
            a_in = ang(vb[0], vb[1], v0[0], v0[1]); a_out = ang(v0[0], v0[1], ve[0], ve[1])
            turn = (math.degrees(a_out - a_in) + 540) % 360 - 180
            desc.append("pos%d %+5.0f deg rank %s" % (k + 1, turn, RS[k]))
        print("  class %d back %-8s : %s" % (c, b, "; ".join(desc)))
