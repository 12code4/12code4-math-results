"""Referee geometry for (3,4,6,4) bond. Independent construction.

Build the rhombitrihexagonal tiling geometrically: unit-side hexagons centred at
L*c(D) where c(D) runs over the centres of the down triangles of T' and
L = 1 + sqrt(3); hexagon vertices at angles 30+60k at circumradius 1.
Edges = all pairs of vertices at Euclidean distance 1.  Then check the vertex
configuration, recover the author's (X, D) labels from geometry, and check the
square / unit description.
"""
import math, itertools, sys
from collections import defaultdict

S3 = math.sqrt(3.0)
L = 1.0 + S3

def emb(i, j):            # T' embedding
    return (i + j / 2.0, j * S3 / 2.0)

def D_corners(i, j):
    return [(i + 1, j), (i, j + 1), (i + 1, j + 1)]

def U_corners(i, j):
    return [(i, j), (i + 1, j), (i, j + 1)]

def centre(pts):
    xs = [emb(*p) for p in pts]
    return (sum(x for x, _ in xs) / 3, sum(y for _, y in xs) / 3)

def build(R):
    """hexagons for D(i,j), |i|,|j| <= R. returns verts list(pos), edges set."""
    verts = []
    vid = {}
    hexof = {}
    for i in range(-R, R + 1):
        for j in range(-R, R + 1):
            cx, cy = centre(D_corners(i, j))
            for k in range(6):
                a = math.radians(30 + 60 * k)
                x, y = L * cx + math.cos(a), L * cy + math.sin(a)
                key = (round(x, 6), round(y, 6))
                if key in vid:
                    raise SystemExit("hexagon vertices coincide?!")
                vid[key] = len(verts)
                verts.append((x, y))
                hexof[vid[key]] = ((i, j), k)
    # edges: pairs at distance 1 (grid hashing)
    cell = defaultdict(list)
    for v, (x, y) in enumerate(verts):
        cell[(math.floor(x), math.floor(y))].append(v)
    edges = set()
    dists = defaultdict(int)
    for v, (x, y) in enumerate(verts):
        cx, cy = math.floor(x), math.floor(y)
        for dx in (-2, -1, 0, 1, 2):
            for dy in (-2, -1, 0, 1, 2):
                for w in cell[(cx + dx, cy + dy)]:
                    if w <= v:
                        continue
                    d = math.hypot(verts[w][0] - x, verts[w][1] - y)
                    if d < 1.5:
                        dists[round(d, 6)] += 1
                    if abs(d - 1) < 1e-9:
                        edges.add((v, w))
    return verts, edges, hexof, dists

def faces_around(verts, adj, v):
    """face sizes around v, in angular order, by tracing faces (planar embedding by angles)."""
    def nbrs_sorted(u):
        return sorted(adj[u], key=lambda w: math.atan2(verts[w][1] - verts[u][1], verts[w][0] - verts[u][0]))
    out = []
    ns = nbrs_sorted(v)
    for w in ns:
        # trace face to the left of directed edge v->w: at each vertex, turn to the next neighbour clockwise from the incoming
        size = 0
        a, b = v, w
        while True:
            size += 1
            nb = nbrs_sorted(b)
            idx = nb.index(a)
            c = nb[(idx - 1) % len(nb)]
            a, b = b, c
            if (a, b) == (v, w) or size > 20:
                break
        out.append(size)
    return out

def canon_cyc(seq):
    n = len(seq)
    cands = []
    for s in (seq, seq[::-1]):
        for r in range(n):
            cands.append(tuple(s[r:] + s[:r]))
    return min(cands)

if __name__ == "__main__":
    R = 7
    verts, edges, hexof, dists = build(R)
    print("vertices", len(verts), "edges", len(edges))
    print("short distances histogram (<1.5):", dict(sorted(dists.items())))
    adj = defaultdict(set)
    for a, b in edges:
        adj[a].add(b); adj[b].add(a)
    # interior vertices
    inner = [v for v in range(len(verts)) if max(abs(hexof[v][0][0]), abs(hexof[v][0][1])) <= R - 2]
    confs = defaultdict(int)
    for v in inner:
        confs[(len(adj[v]), canon_cyc(faces_around(verts, adj, v)))] += 1
    print("interior vertex (degree, face cycle) counts:", dict(confs))
