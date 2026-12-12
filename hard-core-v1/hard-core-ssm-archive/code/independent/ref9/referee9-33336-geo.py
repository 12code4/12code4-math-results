#!/usr/bin/env python3
"""referee9 (2026-12-05): geometry check of 3-3-3-3-6.lat against the true 3^4.6 (snub hexagonal) tiling.
True model: triangular lattice points i*a + j*b (a=(1,0), b=(1/2,sqrt3/2)) minus the perfect code
i + 3j = 0 (mod 7) (one hand; the mirror hand is i + 5j = 0 mod 7).  Rotation = true ccw angle order.
.lat model: as read by arch_free.c (class = (x mod N, y mod N), rotation = ccw atan2 order of the
integer displacement vectors).  We search for a rotation-system-preserving (or -reversing) isomorphism
by propagating from one dart, check translation equivariance, primitivity, faces, Euler, and the rule."""
import sys, math
from collections import deque
LAT = sys.argv[1] if len(sys.argv) > 1 else '<repo>/problems/saw/src/lattices/3-3-3-3-6.lat'
HAND = 3  # code i + HAND*j = 0 mod 7

# ---------- .lat model ----------
tok = open(LAT).read().split()
N, V = int(tok[0]), int(tok[1]); p = 2
cls = {}; pos = []; disp = []
for c in range(V):
    x, y, d = int(tok[p]), int(tok[p+1]), int(tok[p+2]); p += 3
    ds = [(int(tok[p+2*k]), int(tok[p+2*k+1])) for k in range(d)]; p += 2*d
    cls[(x % N, y % N)] = c; pos.append((x % N, y % N)); disp.append(ds)
assert p == len(tok), 'trailing tokens'
def lat_nbrs_ccw(v):
    c = cls[(v[0] % N, v[1] % N)]
    ds = sorted(disp[c], key=lambda e: math.atan2(e[1], e[0]))
    angs = [math.atan2(e[1], e[0]) for e in ds]
    assert len(set(angs)) == len(angs)
    return [(v[0]+e[0], v[1]+e[1]) for e in ds]
# symmetry of the .lat adjacency
for c in range(V):
    for e in disp[c]:
        x, y = pos[c][0]+e[0], pos[c][1]+e[1]
        assert (x % N, y % N) in cls, 'edge to non-vertex'
        assert (-e[0], -e[1]) in disp[cls[(x % N, y % N)]], 'asymmetric'
    assert len(set(disp[c])) == len(disp[c])
print('lat: N=%d V=%d degrees %s' % (N, V, [len(d) for d in disp]))

# ---------- true model ----------
def kept(i, j): return (i + HAND*j) % 7 != 0
TRI = [(1,0),(0,1),(-1,1),(-1,0),(0,-1),(1,-1)]   # ccw order of the 6 triangular directions
def true_nbrs_ccw(v):
    return [(v[0]+a, v[1]+b) for (a, b) in TRI if kept(v[0]+a, v[1]+b)]
def xy(v): return (v[0] + 0.5*v[1], v[1]*math.sqrt(3)/2)

# ---------- isomorphism by propagation ----------
R = 30
def try_iso(lv0, tv0, shift, orient):
    phi = {lv0: tv0}
    # anchor: lat ccw nbr k of lv0 -> true nbr (orient*k + shift) of tv0
    Q = deque([(lv0, 0)]); seen = {lv0}
    ln0 = lat_nbrs_ccw(lv0); tn0 = true_nbrs_ccw(tv0)
    first = {lv0: (0, shift)}  # index pairing: lat index li -> true index (ti0 + orient*(li-li0))
    inv = {tv0: lv0}
    while Q:
        v, dd = Q.popleft()
        ln = lat_nbrs_ccw(v); tn = true_nbrs_ccw(phi[v])
        if len(ln) != len(tn): return None
        li0, ti0 = first[v]
        for li, u in enumerate(ln):
            tu = tn[(ti0 + orient*(li - li0)) % len(tn)]
            if u in phi:
                if phi[u] != tu: return None
            else:
                if tu in inv: return None
                phi[u] = tu; inv[tu] = u
                # pairing at u: the dart u->v must map to tu->phi[v]
                lnu = lat_nbrs_ccw(u); tnu = true_nbrs_ccw(tu)
                if v not in lnu or phi[v] not in tnu: return None
                first[u] = (lnu.index(v), tnu.index(phi[v]))
                if dd + 1 < R: Q.append((u, dd+1))
            # check the pairing at u is consistent with this dart
            lnu = lat_nbrs_ccw(u); tnu = true_nbrs_ccw(tu)
            a, b = first[u]
            if tnu[(b + orient*(lnu.index(v) - a)) % len(tnu)] != phi[v]: return None
    return phi

lv0 = pos[0]; tv0 = (1, 0)
sols = []
for orient in (1, -1):
    for shift in range(5):
        phi = try_iso(lv0, tv0, shift, orient)
        if phi: sols.append((orient, shift, phi))
print('rotation-consistent isomorphisms of radius-%d balls found: %d  %s' % (R, len(sols), [(o, s) for o, s, _ in sols]))
assert sols
orient, shift, phi = sols[0]
print('using orientation %s (+1 = lat ccw -> true ccw)' % ('preserving' if orient == 1 else 'reversing'))
print('ball size', len(phi))

# translation equivariance
def tdiff(u, v): return (u[0]-v[0], u[1]-v[1])
T = []
for per in [(N, 0), (0, N)]:
    vecs = set()
    for v, tv in phi.items():
        w = (v[0]+per[0], v[1]+per[1])
        if w in phi: vecs.add(tdiff(phi[w], tv))
    print('period', per, '-> true displacements', vecs)
    assert len(vecs) == 1
    T.append(vecs.pop())
det = T[0][0]*T[1][1] - T[0][1]*T[1][0]
print('true translation vectors (tri coords):', T, ' det =', det)
for t in T: assert (t[0] + HAND*t[1]) % 7 == 0, 'not a symmetry translation'
assert abs(det) == 7, 'not a primitive cell of the symmetry translation lattice (index 7 in tri)'
# the 6 classes map to 6 distinct orbits of the true vertex set mod <T>
def red(v):  # reduce true vertex mod lattice spanned by T (exact via Cramer with det)
    a = (v[0]*T[1][1] - v[1]*T[1][0]); b = (-v[0]*T[0][1] + v[1]*T[0][0])
    fa, fb = math.floor(a/det), math.floor(b/det)
    return (v[0]-fa*T[0][0]-fb*T[1][0], v[1]-fa*T[0][1]-fb*T[1][1])
imgs = set(red(phi[pos[c]]) for c in range(V))
print('class images mod T distinct:', len(imgs), '(cell has 7 tri points, 6 kept)')
assert len(imgs) == 6

# true model: the TRI list is in ccw angle order (0, 60, ..., 300 degrees), so true_nbrs_ccw is ccw
angs = [math.atan2(xy(d)[1], xy(d)[0]) % (2*math.pi) for d in TRI]
assert all(angs[k] < angs[k+1] for k in range(5))

# faces around each class in the .lat rotation system (face tracing: next = successor of back dart, cw)
def face_sizes(v):
    ln = lat_nbrs_ccw(v); sizes = []
    for k in range(len(ln)):
        # face between ln[k] and ln[k+1] (ccw): walk v -> ln[k+1]... trace with "turn" rule
        a, b = v, ln[(k+1) % len(ln)]; n = 0; start = (a, b)
        while True:
            n += 1
            nb = lat_nbrs_ccw(b); i = nb.index(a)
            a, b = b, nb[(i+1) % len(nb)]   # next ccw after back edge = consistent face traversal
            if (a, b) == start or n > 50: break
        sizes.append(n)
    return sizes
for c in range(V):
    print('class %d faces around (ccw):' % c, face_sizes(pos[c]))
# Euler on torus quotient: V - E + F = 0
Fd = set()
for c in range(V):
    v = pos[c]
    for u in lat_nbrs_ccw(v):
        a, b = v, u; cyc = []
        while True:
            key = ((a[0] % N, a[1] % N), (b[0]-a[0], b[1]-a[1]))
            cyc.append(key)
            nb = lat_nbrs_ccw(b); i = nb.index(a); a, b = b, nb[(i+1) % len(nb)]
            if ((a[0] % N, a[1] % N), (b[0]-a[0], b[1]-a[1])) == cyc[0]: break
        Fd.add(frozenset(cyc))
E = sum(len(d) for d in disp)//2
print('torus: V=%d E=%d F=%d  V-E+F=%d' % (V, E, len(Fd), V - E + len(Fd)))
# chirality check: the mirror image (HAND=5) is not related by an orientation-preserving map here
print('chirality: HAND=%d, isomorphism is orientation-%s (HAND=5 gives the reverse)' % (HAND, 'preserving' if orient == 1 else 'reversing'))
