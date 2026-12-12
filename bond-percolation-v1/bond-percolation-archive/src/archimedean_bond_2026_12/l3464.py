"""(3,4,6,4) bond by substitution against a generator on the triangular hyperlattice of B-centres.
(Claude, 2026-12-07)

Geometry.  T' = triangular lattice of points z(i,j) (B-sites of the honeycomb H).  A-sites = up
triangles U(i,j) = {z(i,j), z(i+1,j), z(i,j+1)}; faces of H = down triangles D(i,j) =
{z(i+1,j), z(i,j+1), z(i+1,j+1)}.  (3,4,6,4) = H with every vertex blown up to a triangle and every
edge to a square: vertices = pairs (X, D) with X an H-vertex (U or z) and D an H-face at X.
For each H-edge (U, z): square with A-corners (U,D1),(U,D2), B-corners (z,D1),(z,D2), where D1, D2 are
the two down triangles sharing an edge with U and containing z.  Edges: A-side, B-side, two rungs.

Units (one per B-site z): the 3 squares (U, z), U in up(z).  Terminals: the 6 A-corners.
 lattice law P: all 12 edges at p (the B-sides form z's triangle).
 reference law Q: per square, A-side t, rungs s, a private copy of each B-corner, B-side y between
   the two copies, arms r from each copy to a centre vertex z.  Centre is internal.
Reference lattice = union over z = generator on T' per up triangle U:
   A-triangle (t) + for each of U's 3 corners z: rungs s, B-side y, arms r to the terminal z.
   BR Cor. 2.3: crit = P_ABC - P_empty of this generator decides the status.
"""
from fractions import Fraction as F
from itertools import product
import math

def up(i, j): return ((i, j), (i + 1, j), (i, j + 1))
def down(i, j): return ((i + 1, j), (i, j + 1), (i + 1, j + 1))

def ups_of(z):
    i, j = z
    return [(i, j), (i - 1, j), (i, j - 1)]

def downs_adjacent_to_up(u):
    i, j = u          # down triangles sharing an edge with up(i,j)
    return [(i, j), (i - 1, j), (i, j - 1)]

def square(u, z):
    """(D1, D2) for H-edge (U(u), z): down triangles adjacent to U containing z, in a fixed order."""
    Ds = [d for d in downs_adjacent_to_up(u) if z in down(*d)]
    assert len(Ds) == 2, (u, z, Ds)
    return tuple(sorted(Ds))

def zpos(z):
    i, j = z
    return (i + 0.5 * j, j * math.sqrt(3) / 2)

def cen(tri):
    ps = [zpos(z) for z in tri]
    return (sum(p[0] for p in ps) / 3, sum(p[1] for p in ps) / 3)

def vpos(v):
    kind, x, d = v
    X = cen(up(*x)) if kind == "A" else zpos(x)
    D = cen(down(*d))
    lam = 0.42 if kind == "A" else 0.36
    return (X[0] + lam * (D[0] - X[0]), X[1] + lam * (D[1] - X[1]))

def unit_edges(z):
    """Lattice edges of the B-unit of z, as pairs of vertex keys."""
    E = []
    for u in ups_of(z):
        D1, D2 = square(u, z)
        a1, a2, b1, b2 = ("A", u, D1), ("A", u, D2), ("B", z, D1), ("B", z, D2)
        E += [(a1, a2), (b1, b2), (a1, b1), (a2, b2)]
    return E

def unit_terminals(z):
    T = []
    for u in ups_of(z):
        D1, D2 = square(u, z)
        T += [("A", u, D1), ("A", u, D2)]
    return T

# ------------------------------------------------------------------ exact laws
def rgs(roots):
    lab, out = {}, []
    for r in roots:
        if r not in lab: lab[r] = len(lab)
        out.append(lab[r])
    return tuple(out)

class UF:
    def __init__(self): self.p = {}
    def f(self, x):
        while self.p.get(x, x) != x:
            self.p[x] = self.p.get(self.p[x], self.p[x]); x = self.p[x]
        return x
    def u(self, a, b):
        a, b = self.f(a), self.f(b)
        if a != b: self.p[a] = b

def brute_law(terms, edges):
    """edges: list of (u, v, prob). Law over RGS partitions of terms (dict)."""
    law = {}
    for st in product((0, 1), repeat=len(edges)):
        w = F(1); uf = UF()
        for (a, b, q), s in zip(edges, st):
            w *= q if s else 1 - q
            if s: uf.u(a, b)
        if w == 0: continue
        k = rgs([uf.f(t) for t in terms])
        law[k] = law.get(k, 0) + w
    return law

def side_law(t, s, y, r):
    """One square side of the reference: law over partitions of (a1, a2, Z)."""
    return brute_law(["a1", "a2", "Z"], [("a1", "a2", t), ("a1", "b1", s), ("a2", "b2", s),
                                         ("b1", "b2", y), ("b1", "Z", r), ("b2", "Z", r)])

def glue_sides(sides, terms_of_side, outterms):
    """Combine independent pieces; each piece has a law over partitions of its terminal list."""
    law = {}
    keys = [list(sl.items()) for sl in sides]
    for combo in product(*keys):
        w = F(1); uf = UF()
        for (part, prob), tl in zip(combo, terms_of_side):
            w *= prob
            first = {}
            for lab, v in zip(part, tl):
                if lab in first: uf.u(first[lab], v)
                else: first[lab] = v
        k = rgs([uf.f(v) for v in outterms])
        law[k] = law.get(k, 0) + w
    return law

def ref_unit_law(z, t, s, y, r):
    sl = side_law(t, s, y, r)
    tl, terms = [], unit_terminals(z)
    for k in range(3):
        tl.append([terms[2 * k], terms[2 * k + 1], "Z"])
    return glue_sides([sl] * 3, tl, terms)

def lat_unit_law(z, p):
    return brute_law(unit_terminals(z), [(a, b, p) for a, b in unit_edges(z)])

def generator_crit(t, s, y, r):
    """Generator on up triangle: A-triangle (t) + for each corner Zk: side (a_k, a_{k+1}, Zk)."""
    sl = side_law(t=F(0), s=s, y=y, r=r)      # A-side is the triangle edge; add it separately
    tri = brute_law(["a0", "a1", "a2"], [("a0", "a1", t), ("a1", "a2", t), ("a0", "a2", t)])
    # side k joins A-edge (a_k, a_{k+1}) to the B-centre opposite? -> to corner Z_k
    pieces = [tri, sl, sl, sl]
    tl = [["a0", "a1", "a2"], ["a0", "a1", "Z0"], ["a1", "a2", "Z1"], ["a2", "a0", "Z2"]]
    L = glue_sides(pieces, tl, ["Z0", "Z1", "Z2"])
    return L.get((0, 0, 0), 0) - L.get((0, 1, 2), 0)
