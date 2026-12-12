"""General regions: a set of T-cells that is a set of coset representatives of a sublattice
Lambda of Z^2 (so its Lambda-translates tile the cell set), for a Lambda-periodic pattern.
Boundary = vertices that lie in some cell outside the region; listed in the cyclic order of the
outer face of the region graph (all T-edges of the region's cells).  (Claude, 2026-12-07)"""
import math
from fractions import Fraction as F

def cell_vertices(i, j):
    return [(i, j), (i + 1, j), (i, j + 1)]

def emb(v):
    x, y = v
    return (x + 0.5 * y, y * math.sqrt(3) / 2)

def det(L):
    (a, b), (c, d) = L
    return a * d - b * c

def reduce_mod(v, L):
    """Canonical rep of v mod Lambda (via Smith-like Hermite form: solve rationally, floor)."""
    (a, b), (c, d) = L
    D = det(L)
    x, y = v
    # coordinates s,t with v = s*(a,b) + t*(c,d)
    s = F(x * d - y * c, D); t = F(a * y - b * x, D)
    fs, ft = math.floor(s), math.floor(t)
    return (x - fs * a - ft * c, y - fs * b - ft * d)

class Region:
    def __init__(self, cells, L, pat, ox=0, oy=0):
        self.cells = list(cells); self.L = L; self.pat = pat; self.ox, self.oy = ox, oy
        assert abs(det(L)) == len(self.cells), "region size != index of Lambda"
        reps = {reduce_mod(c, L) for c in self.cells}
        assert len(reps) == len(self.cells), "cells not distinct mod Lambda"
        for (i, j) in [(x, y) for x in range(-9, 10) for y in range(-9, 10)]:
            for l in L:
                assert pat["keep"](i + ox, j + oy) == pat["keep"](i + l[0] + ox, j + l[1] + oy), "pattern not Lambda-periodic"
        cs = set(self.cells)
        V = sorted({v for c in self.cells for v in cell_vertices(*c)})
        self.V = V
        def cells_of(v):
            x, y = v
            return [(x, y), (x - 1, y), (x, y - 1)]
        self.bset = {v for v in V if any(c not in cs for c in cells_of(v))}
        self.boundary = self._cyclic_boundary()
        self.vid = {v: k for k, v in enumerate(V)}

    def _cyclic_boundary(self):
        adj = {v: set() for v in self.V}
        for (i, j) in self.cells:
            a, b, c = cell_vertices(i, j)
            for u, w in [(a, b), (a, c), (b, c)]:
                adj[u].add(w); adj[w].add(u)
        order = {}
        for v in self.V:
            pv = emb(v)
            order[v] = sorted(adj[v], key=lambda w: math.atan2(emb(w)[1] - pv[1], emb(w)[0] - pv[0]))
        # face traversal: from directed edge (u->v), next = (v -> w) with w = predecessor of u in v's ccw order
        seen = set(); faces = []
        for u in self.V:
            for v in order[u]:
                if (u, v) in seen: continue
                face = []; e = (u, v)
                while e not in seen:
                    seen.add(e); face.append(e[0])
                    a, b = e; lst = order[b]; k = lst.index(a)
                    e = (b, lst[(k - 1) % len(lst)])
                faces.append(face)
        def area(f):
            s = 0
            for k in range(len(f)):
                x1, y1 = emb(f[k]); x2, y2 = emb(f[(k + 1) % len(f)])
                s += x1 * y2 - x2 * y1
            return s / 2
        outer = min(faces, key=area)
        assert area(outer) < 0
        cyc = [v for v in outer if v in self.bset]
        assert len(cyc) == len(set(cyc)) == len(self.bset), ("boundary not simple on outer face", len(cyc), len(set(cyc)), len(self.bset))
        return cyc

    def write_input(self, path, p, a, c=None, y=None, kind="lower", K=58):
        """Reference: either homogeneous (a, c, y), or a = function (i, j) -> (qAB, qAC, qBC)
        evaluated at absolute cell coordinates (i + ox, j + oy)."""
        from front import cell_law, PARTS, dec
        refq = a if callable(a) else (lambda i, j: (a, c, y))
        cells = sorted(self.cells, key=lambda t: (t[1], t[0]))
        with open(path, "w") as f:
            f.write(f"KIND {kind}\nK {K}\nB {len(self.boundary)} " + " ".join(str(self.vid[v]) for v in self.boundary) + "\n")
            f.write(f"U {len(cells)}\n")
            for (i, j) in cells:
                kp = self.pat["keep"](i + self.ox, j + self.oy)
                Pl = cell_law(*(p if t else F(0) for t in kp))
                Q = cell_law(*refq(i + self.ox, j + self.oy))
                tv = [self.vid[v] for v in cell_vertices(i, j)]
                f.write(f"T 3 {tv[0]} {tv[1]} {tv[2]}\nL 5\n")
                for part, x, q in zip(PARTS, Pl, Q):
                    f.write(" ".join(map(str, part)) + f" {dec(x)} {dec(q)}\n")

# ---------------------------------------------------------------- standard regions
def rect(k, l):
    return [(i, j) for j in range(l) for i in range(k)], ((k, 0), (0, l))

def hexblob(cells, L):
    return list(cells), L
