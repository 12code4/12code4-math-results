"""Structural test of the (3,4,6,4) construction in l3464.py (Claude, 2026-12-07): on a large
patch, every interior vertex has degree 4 and vertex configuration (3,4,6,4) (faces of the
planar embedding vpos, read in cyclic order); the units partition the edges; every A-corner lies
in exactly two units and every B-corner in exactly one."""
import math
from collections import Counter
from l3464 import unit_edges, unit_terminals, vpos

N = 8
zs = [(i, j) for i in range(-N, N) for j in range(-N, N)]
E = Counter(); Bcount = Counter(); Acount = Counter()
for z in zs:
    for a, b in unit_edges(z):
        E[frozenset((a, b))] += 1
        for v in (a, b):
            if v[0] == "B": Bcount[(v, z)] += 1
    for a in unit_terminals(z): Acount[a] += 1
assert all(c == 1 for c in E.values()), "edge in two units"
Bunits = Counter(v for (v, z) in Bcount)
adj = {}
for e in E:
    a, b = tuple(e); adj.setdefault(a, set()).add(b); adj.setdefault(b, set()).add(a)
order = {v: sorted(adj[v], key=lambda w: math.atan2(vpos(w)[1] - vpos(v)[1], vpos(w)[0] - vpos(v)[0])) for v in adj}
def face_len(u, v):
    n, e = 0, (u, v)
    while True:
        n += 1
        a, b = e; lst = order[b]; k = lst.index(a); e = (b, lst[(k - 1) % len(lst)])
        if e == (u, v) or n > 20: return n
interior = [v for v in adj if v[0] == "A" and max(abs(v[1][0]), abs(v[1][1])) < N - 3]
interior += [v for v in adj if v[0] == "B" and max(abs(v[1][0]), abs(v[1][1])) < N - 3]
confs = Counter()
for v in interior:
    assert len(adj[v]) == 4, (v, len(adj[v]))
    fl = [face_len(v, w) for w in order[v]]
    # canonical cyclic form
    rots = [tuple(fl[k:] + fl[:k]) for k in range(4)]; rots += [tuple(reversed(r)) for r in rots]
    confs[min(rots)] += 1
print("interior vertices:", len(interior), "configurations:", dict(confs))
assert set(confs) == {(3, 4, 6, 4)}
print("A-corners in exactly 2 units (interior):", all(Acount[a] == 2 for a in Acount if max(abs(a[1][0]), abs(a[1][1])) < N - 3))
print("B-corners in exactly 1 unit:", all(c == 1 for c in Counter(v for (v, z) in Bcount).values()))
print("OK")
