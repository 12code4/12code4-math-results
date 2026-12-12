#!/usr/bin/env python3
"""Independent re-verification of the lab's substitution certificates (Claude, Lane 8 wrap-up,
2026-11-26).  Written from the mathematical definitions in JOURNAL.md (Entries 4, 7, 12) and
lab notes / notes/entry-draft-4612-upper.md, NOT from kagome_regions.py /
archimedean_regions.py / law4612.py (only the parameter order and the region names were looked up).

This front-end (exact rational arithmetic, fractions only):
  * builds the lattice region G and the reference region G' from its own geometry
    (kagome / martini; (4,8^2) / wedge-decorated Z^2; (4,6,12) / B-centred T-reference with
    arbitrary piece laws), checks tiling, edge-disjointness and the boundary on a window;
  * computes every unit's boundary-partition law EXACTLY by brute force over all bond
    configurations (and, for (4,6,12) B-units, over the 5^3 piece outcomes);
  * checks the sign of the reference's crit = mu_ABC - mu_empty EXACTLY by brute force over the
    generator (Bollobas-Riordan Cor. 2.3), and compares it with the closed forms quoted in the
    journal;
  * writes the unit laws (40 significant digits) for the C engine claude_indep_check.c, which
    glues the units, builds NC(n) and its covers, bounds W <= 2^K (Q-P) rigorously and runs an
    integer max-flow, then verifies the flow independently.

Usage:
  python claude_indep_subst.py CASE OUTFILE        (CASE in the CASES dict below)
  python claude_indep_subst.py --selftest
"""
from __future__ import annotations

import itertools
import math
import sys
from fractions import Fraction as Fr

SQ3 = math.sqrt(3.0)


# ============================================================ generic helpers
def rgs(labels):
    mp = {}
    return tuple(mp.setdefault(a, len(mp)) for a in labels)


class UF:
    def __init__(self, n):
        self.p = list(range(n))

    def f(self, x):
        p = self.p
        while p[x] != x:
            p[x] = p[p[x]]
            x = p[x]
        return x

    def u(self, a, b):
        a, b = self.f(a), self.f(b)
        if a != b:
            self.p[b] = a


def bond_poly(edges, classes, terms):
    """Exact brute force: dict partition(RGS over terms) -> dict(count vector per class) -> #configs.
    edges: list of (u,v); classes: class index per edge."""
    verts = sorted({v for e in edges for v in e} | set(terms), key=repr)
    idx = {v: i for i, v in enumerate(verts)}
    E = [(idx[a], idx[b]) for a, b in edges]
    ncls = max(classes) + 1
    T = [idx[t] for t in terms]
    out = {}
    m = len(E)
    for mask in range(1 << m):
        uf = UF(len(verts))
        cnt = [0] * ncls
        for k in range(m):
            if mask >> k & 1:
                uf.u(*E[k])
                cnt[classes[k]] += 1
        part = rgs([uf.f(t) for t in T])
        d = out.setdefault(part, {})
        key = tuple(cnt)
        d[key] = d.get(key, 0) + 1
    sizes = [classes.count(c) for c in range(ncls)]
    return out, sizes


def eval_poly(poly, sizes, probs):
    """Exact law from a bond polynomial at rational class probabilities."""
    law = {}
    for part, d in poly.items():
        s = Fr(0)
        for key, c in d.items():
            term = Fr(c)
            for k, n, p in zip(key, sizes, probs):
                term *= p ** k * (1 - p) ** (n - k)
            s += term
        law[part] = s
    assert sum(law.values()) == 1
    return law


# ============================================================ kagome / martini
# Triangular lattice T: vertex (i,j) at (i + j/2, j*sqrt3/2).  Kagome vertices = midpoints of
# T-edges, represented as frozenset({x, y}) of T-vertices.  Hexagram tile at a T-vertex x with
# (i - j) % 3 == 0: the kagome triangles of the 6 T-triangles around x (18 edges); tip = midpoint
# of the T-edge opposite x.  Martini: every DOWN T-triangle's kagome triangle -> 3-star (s);
# up-triangles keep their 3 edges (t).
TDIRS = [(1, 0), (0, 1), (-1, 1), (-1, 0), (0, -1), (1, -1)]


def tadd(a, b):
    return (a[0] + b[0], a[1] + b[1])


def is_up(tri):
    s = sorted(v[0] + v[1] for v in tri)
    return s[0] < s[1]          # up: sums (s, s+1, s+1); down: (s+1, s+1, s+2)


def kag_xy(m):
    (a, b) = tuple(m)
    xa = (a[0] + a[1] / 2, a[1] * SQ3 / 2)
    xb = (b[0] + b[1] / 2, b[1] * SQ3 / 2)
    return ((xa[0] + xb[0]) / 2, (xa[1] + xb[1]) / 2)


def kag_tile(x, martini, p=None, s=None, t=None):
    """Returns (edges, classes, tips).  classes: kagome 0 (p); martini 0 = t, 1 = s."""
    assert (x[0] - x[1]) % 3 == 0
    edges, cls, tips = [], [], []
    for k in range(6):
        y, z = tadd(x, TDIRS[k]), tadd(x, TDIRS[(k + 1) % 6])
        tri = (x, y, z)
        mxy, mxz, myz = frozenset((x, y)), frozenset((x, z)), frozenset((y, z))
        tips.append(myz)
        if martini and not is_up(tri):
            c = ("star", frozenset(tri))
            edges += [(c, mxy), (c, mxz), (c, myz)]
            cls += [1, 1, 1]
        else:
            edges += [(mxy, mxz), (mxz, myz), (mxy, myz)]
            cls += [0, 0, 0]
    return edges, cls, tips


KA, KB = (1, 1), (-1, 2)          # tile lattice basis (T-coordinates); neighbours: +-A, +-B, +-(A-B)
KREG = {                          # region: tiles (m,n) -> x = m*A + n*B; translation generators
    "R1": ([(0, 0)], [(1, 0), (0, 1)]),
    "R2": ([(0, 0), (1, 0)], [(2, 0), (0, 1)]),
    "R3": ([(0, 0), (1, 0), (0, 1)], [(1, 1), (-1, 2)]),
    "R4": ([(0, 0), (1, 0), (0, 1), (1, 1)], [(2, 0), (0, 2)]),
}


def kx(mn):
    m, n = mn
    return (m * KA[0] + n * KB[0], m * KA[1] + n * KB[1])


# ============================================================ (4,8^2) / wedge-decorated Z^2
# Square at (i,j) with corners ('q',i,j,k), k = 0 E, 1 N, 2 W, 3 S; bridges E(i,j)-W(i+1,j),
# N(i,j)-S(i,j+1).  Unit (i,j) = 4 sides + its E and N bridges (lattice, all p).
# Reference unit: centre ('c',i,j), arms r1 to E,N, r2 to W,S, kept E-N side (y), bridges (b).
def qv(i, j, k):
    return ("q", i, j, k % 4)


def q_xy(v):
    _, i, j, k = v
    return (i + 0.3 * math.cos(math.pi * k / 2), j + 0.3 * math.sin(math.pi * k / 2))


def unit488(i, j, ref):
    br = [(qv(i, j, 0), qv(i + 1, j, 2)), (qv(i, j, 1), qv(i, j + 1, 3))]
    terms = [qv(i, j, 2), qv(i, j, 3), qv(i + 1, j, 2), qv(i, j + 1, 3)]
    if not ref:
        sq = [(qv(i, j, k), qv(i, j, k + 1)) for k in range(4)]
        return sq + br, [0] * 6, terms
    c = ("c", i, j)
    arms = [(c, qv(i, j, 0)), (c, qv(i, j, 1)), (c, qv(i, j, 2)), (c, qv(i, j, 3))]
    side = [(qv(i, j, 0), qv(i, j, 1))]
    # classes: 0 r1, 1 r2, 2 b, 3 y
    return arms + br + side, [0, 0, 1, 1, 2, 2, 3], terms


# ============================================================ (4,6,12)
# Honeycomb H: A(i,j) at i*(sqrt3,0) + j*(sqrt3/2, 3/2); B(i,j) = A(i,j) + (0,1).
# A(i,j) ~ B(i,j), B(i+1,j-1), B(i,j-1).  Each H-vertex v -> hexagon with corners at
# v + RHO*e(phi -+ 30deg) for each H-edge direction phi (square side facing that neighbour);
# the other 3 hexagon sides are connectors.  Each H-edge -> 2 parallel bridges.
RHO = 0.3


def site_xy(t, i, j):
    x, y = SQ3 * i + SQ3 / 2 * j, 1.5 * j
    return (x, y + 1.0) if t == "B" else (x, y)


def nbrs(t, i, j):
    if t == "A":
        return [("B", i, j), ("B", i + 1, j - 1), ("B", i, j - 1)]
    return [("A", i, j), ("A", i - 1, j + 1), ("A", i, j + 1)]


def vid(x, y):
    return ("v", round(x * 1e6), round(y * 1e6))


def vxy(v):
    return (v[1] / 1e6, v[2] / 1e6)


def hexa(site):
    """corners: dict nb_site -> (u1, u2) (u1 at phi-30, u2 at phi+30 = counter-clockwise order)."""
    x0, y0 = site_xy(*site)
    out = {}
    for nb in nbrs(*site):
        x1, y1 = site_xy(*nb)
        phi = math.atan2(y1 - y0, x1 - x0)
        cs = []
        for d in (-math.pi / 6, math.pi / 6):
            cs.append(vid(x0 + RHO * math.cos(phi + d), y0 + RHO * math.sin(phi + d)))
        out[nb] = tuple(cs)
    return out


def hex_sides(site):
    """(square sides, connector sides) of the hexagon of `site`, corners sorted by angle."""
    hx = hexa(site)
    x0, y0 = site_xy(*site)
    corners = sorted({c for pr in hx.values() for c in pr},
                     key=lambda v: math.atan2(vxy(v)[1] - y0, vxy(v)[0] - x0))
    assert len(corners) == 6
    sq = {frozenset(pr) for pr in hx.values()}
    sides = [(corners[k], corners[(k + 1) % 6]) for k in range(6)]
    squares = [e for e in sides if frozenset(e) in sq]
    conn = [e for e in sides if frozenset(e) not in sq]
    assert len(squares) == 3 and len(conn) == 3
    return squares, conn


def bridges(a_site):
    """The 6 bridges of A-site a: (A-corner, B-corner), paired by parallel position."""
    ha = hexa(a_site)
    out = []
    for nb, (a1, a2) in ha.items():
        b1, b2 = hexa(nb)[a_site]
        # pair by distance (bridges are the two short parallel edges of the square)
        for a in (a1, a2):
            d = sorted(((math.dist(vxy(a), vxy(b)), b) for b in (b1, b2)))
            assert d[0][0] < d[1][0] - 1e-6
            out.append((a, d[0][1]))
    assert len({b for _, b in out}) == 6
    return out


def unitA(site, ref):
    sq, cn = hex_sides(site)
    br = bridges(site)
    edges = sq + cn + br
    terms = [b for _, b in br]
    if not ref:
        return edges, [0] * 12, terms
    return edges, [0] * 3 + [1] * 3 + [2] * 6, terms      # 0 h1 (square sides), 1 h2, 2 b


PIECES = {0: ((0, 1), (0, 2)), 1: ((0, 1),), 2: ((0, 2),), 3: ((1, 2),), 4: ()}
# piece outcome on (u1, u2, C): 0 all (alpha), 1 u1u2|C (beta), 2 u1C|u2 (gamma1),
# 3 u2C|u1 (gamma2), 4 none (eps)


def unitB_terms(site):
    hx = hexa(site)
    x0, y0 = site_xy(*site)
    return sorted({c for pr in hx.values() for c in pr},
                  key=lambda v: math.atan2(vxy(v)[1] - y0, vxy(v)[0] - x0))


def unitB_lattice(site):
    sq, cn = hex_sides(site)
    return sq + cn, [0] * 6, unitB_terms(site)


def unitB_ref_law(site, piece):
    """Exact law of the B reference unit: 3 independent pieces joined at the centre."""
    terms = unitB_terms(site)
    hx = hexa(site)
    pos = {v: k for k, v in enumerate(terms)}
    pairs = [hx[nb] for nb in nbrs(*site)]
    law = {}
    for combo in itertools.product(range(5), repeat=3):
        uf = UF(7)
        pr = Fr(1)
        for (u1, u2), o in zip(pairs, combo):
            loc = (pos[u1], pos[u2], 6)
            for a, b in PIECES[o]:
                uf.u(loc[a], loc[b])
            pr *= piece[o]
        part = rgs([uf.f(k) for k in range(6)])
        law[part] = law.get(part, 0) + pr
    assert sum(law.values()) == 1
    return terms, law


def faces_sites(i, j):
    """6 H-sites around the face f(i,j) = A(i,j) + (sqrt3/2, 1/2), in angular order."""
    fx, fy = site_xy("A", i, j)
    fx, fy = fx + SQ3 / 2, fy + 0.5
    out = []
    for t in "AB":
        for a in range(i - 3, i + 4):
            for b in range(j - 3, j + 4):
                x, y = site_xy(t, a, b)
                if abs(math.hypot(x - fx, y - fy) - 1) < 1e-9:
                    out.append((t, a, b))
    assert len(out) == 6
    out.sort(key=lambda s: math.atan2(site_xy(*s)[1] - fy, site_xy(*s)[0] - fx))
    return out


# ============================================================ regions
class Region:
    """units: list of (terms, lawP, lawQ) with laws dict RGS(terms) -> Fraction;
    boundary: cyclic list; edgesP/edgesQ: list of (edge set per unit) for geometry checks."""

    def __init__(self, units, boundary, info):
        self.units, self.boundary, self.info = units, boundary, info


def boundary_of(units_terms, xy):
    cnt = {}
    for terms in units_terms:
        for v in set(terms):
            cnt[v] = cnt.get(v, 0) + 1
    return cnt


def cyclic(bnd, xy):
    cx = sum(xy(v)[0] for v in bnd) / len(bnd)
    cy = sum(xy(v)[1] for v in bnd) / len(bnd)
    return sorted(bnd, key=lambda v: math.atan2(xy(v)[1] - cy, xy(v)[0] - cx))


def check_tiling(region_cells, translates, L):
    """region_cells(shift) -> (list of cells (hashable, e.g. frozenset edges or piece ids) with
    their vertex sets) ; checks: translates' cells pairwise distinct; returns the set of vertices of
    translate 0 that occur in other translates."""
    owner = {}
    vown = {}
    for sh in translates:
        for cell, verts in region_cells(sh):
            assert cell not in owner, ("cell in two translates", cell)
            owner[cell] = sh
            for v in verts:
                vown.setdefault(v, set()).add(sh)
    return owner, vown


def build_kagome(name, p, s, t, L=3):
    tiles, (g1, g2) = KREG[name]
    xs = [kx(mn) for mn in tiles]
    unitsP, unitsQ = [], []
    polyK = polyM = None
    for x in xs:
        eK, cK, tips = kag_tile(x, False)
        eM, cM, tipsM = kag_tile(x, True)
        assert tips == tipsM
        # laws: compute the polynomial on the tile at the origin and translate (tiles are
        # translates; we re-derive by brute force for the first tile and check translation
        # covariance of the tip list structurally below)
        unitsP.append((eK, cK, tips))
        unitsQ.append((eM, cM, tips))
    # brute-force polynomials per tile (each tile separately: no translation assumption)
    units = []
    for (eK, cK, tips), (eM, cM, _) in zip(unitsP, unitsQ):
        pk, sk = bond_poly(eK, cK, tips)
        pm, sm = bond_poly(eM, cM, tips)
        lawP = eval_poly(pk, sk, [p])
        lawQ = eval_poly(pm, sm, [t, s])
        units.append((tips, lawP, lawQ))
    # geometry checks on a window of translates
    trans = [(a * g1[0] + b * g2[0], a * g1[1] + b * g2[1]) for a in range(-L, L + 1)
             for b in range(-L, L + 1)]
    bsets = []
    for martini in (False, True):
        def cells(sh, martini=martini):
            out = []
            for m, n in tiles:
                e, _, _ = kag_tile(kx((m + sh[0], n + sh[1])), martini)
                out += [(frozenset(ed), ed) for ed in e]
            return out
        owner, vown = check_tiling(cells, trans, L)
        mine = {v for c, sh in owner.items() if sh == (0, 0) for v in c}
        bnd = {v for v in mine if len(vown[v]) > 1}
        assert all(len(vown[v]) == 2 for v in bnd)
        bsets.append(bnd)
    assert bsets[0] == bsets[1]
    # every tile of a window is in exactly one translate
    cov = {}
    for sh in trans:
        for m, n in tiles:
            cov[(m + sh[0], n + sh[1])] = cov.get((m + sh[0], n + sh[1]), 0) + 1
    assert all(cov.get((m, n)) == 1 for m in range(-2, 3) for n in range(-2, 3))
    cnt = boundary_of([u[0] for u in units], None)
    bnd = {v for v, k in cnt.items() if k == 1}
    assert bnd == bsets[0], "boundary (tips in one tile) != vertices shared with other translates"
    # every edge of the kagome lattice in a central window is covered: each T-triangle in the
    # window belongs to exactly one tile (one colour-0 vertex)
    for i in range(-6, 7):
        for j in range(-6, 7):
            for tri in (((i, j), (i + 1, j), (i, j + 1)), ((i + 1, j), (i, j + 1), (i + 1, j + 1))):
                assert sum((v[0] - v[1]) % 3 == 0 for v in tri) == 1
    order = cyclic(list(bnd), kag_xy)
    info = "kagome/martini %s: %d tiles, n=%d; tiling, edge-disjointness, boundary checked on a " \
           "%dx%d window of translates" % (name, len(tiles), len(order), 2 * L + 1, 2 * L + 1)
    return Region(units, order, info)


def build_488(k, l, p, r1, r2, b, y, L=2):
    units = []
    for j in range(l):
        for i in range(k):
            eG, cG, terms = unit488(i, j, False)
            eR, cR, termsR = unit488(i, j, True)
            assert terms == termsR
            pg, sg = bond_poly(eG, cG, terms)
            pr, sr = bond_poly(eR, cR, terms)
            units.append((terms, eval_poly(pg, sg, [p]), eval_poly(pr, sr, [r1, r2, b, y])))
    trans = [(a * k, c * l) for a in range(-L, L + 1) for c in range(-L, L + 1)]
    bsets = []
    for ref in (False, True):
        def cells(sh, ref=ref):
            out = []
            for j in range(l):
                for i in range(k):
                    e, _, _ = unit488(i + sh[0], j + sh[1], ref)
                    out += [(frozenset(ed), ed) for ed in e]
            return out
        owner, vown = check_tiling(cells, trans, L)
        mine = {v for c, sh in owner.items() if sh == (0, 0) for v in c}
        bsets.append({v for v in mine if len(vown[v]) > 1})
    assert bsets[0] == bsets[1]
    cnt = boundary_of([u[0] for u in units], None)
    bnd = {v for v, kk in cnt.items() if kk == 1}
    assert bnd == bsets[0]
    order = cyclic(list(bnd), q_xy)
    info = "(4,8^2) B%dx%d: %d units, n=%d; tiling/boundary checked on a window" % (
        k, l, k * l, len(order))
    return Region(units, order, info)


def build_4612F(p, h1, h2, b, piece, L=2):
    """Region F around face f(0,0) (colour (i-j)%3 == 0); translates by (1,1), (-1,2) in face
    coordinates.  piece = (alpha, beta, gamma1, gamma2, eps)."""
    sites = faces_sites(0, 0)
    units = []
    for st in sites:
        if st[0] == "A":
            eG, cG, terms = unitA(st, False)
            eR, cR, termsR = unitA(st, True)
            assert terms == termsR
            pg, sg = bond_poly(eG, cG, terms)
            pr, sr = bond_poly(eR, cR, terms)
            units.append((terms, eval_poly(pg, sg, [p]), eval_poly(pr, sr, [h1, h2, b])))
        else:
            eG, cG, terms = unitB_lattice(st)
            pg, sg = bond_poly(eG, cG, terms)
            termsR, lawR = unitB_ref_law(st, piece)
            assert termsR == terms
            units.append((terms, eval_poly(pg, sg, [p]), lawR))
    # geometry: lattice cells = edges; reference cells = A-unit edges + pieces (site, nb)
    trans = [(a * 1 + c * (-1), a * 1 + c * 2) for a in range(-L, L + 1) for c in range(-L, L + 1)]
    bsets = []
    allsites = set()
    for ref in (False, True):
        def cells(sh, ref=ref):
            out = []
            for st in faces_sites(*sh):
                allsites.add(st)
                if st[0] == "A":
                    e, _, _ = unitA(st, ref)
                    out += [(frozenset(ed), ed) for ed in e]
                elif not ref:
                    e, _, _ = unitB_lattice(st)
                    out += [(frozenset(ed), ed) for ed in e]
                else:
                    hx = hexa(st)
                    for nb in nbrs(*st):
                        out.append((("piece", st, nb), hx[nb] + (("C", st),)))
            return out
        owner, vown = check_tiling(cells, trans, L)
        mine = set()
        for c, sh in owner.items():
            if sh == (0, 0):
                if isinstance(c, frozenset):
                    mine |= set(c)
                else:                                   # piece (st, nb) on {u1, u2, C_st}
                    st, nb = c[1], c[2]
                    mine |= set(hexa(st)[nb]) | {("C", st)}
        bsets.append({v for v in mine if len(vown[v]) > 1})
    assert bsets[0] == bsets[1]
    # each H-site of a central window lies in exactly one translate's face
    cnt_sites = {}
    for sh in trans:
        for st in faces_sites(*sh):
            cnt_sites[st] = cnt_sites.get(st, 0) + 1
    for t in "AB":
        for i in range(-1, 2):
            for j in range(-1, 2):
                assert cnt_sites.get((t, i, j)) == 1, (t, i, j)
    cnt = boundary_of([u[0] for u in units], None)
    bnd = {v for v, kk in cnt.items() if kk == 1}
    assert bnd == bsets[0]
    order = cyclic(list(bnd), vxy)
    info = "(4,6,12) F: units %s, n=%d; tiling/boundary checked (lattice and reference cells)" % (
        "".join(s[0] for s in sites), len(order))
    return Region(units, order, info)


# ============================================================ reference criticality (BR Cor 2.3)
def crit_martini(s, t):
    """Generator: up-triangle (t) on u0,u1,u2 + arms (s) u_k - C_k; terminals C_0, C_1, C_2."""
    E = [("u0", "u1"), ("u1", "u2"), ("u0", "u2"), ("u0", "C0"), ("u1", "C1"), ("u2", "C2")]
    poly, sz = bond_poly(E, [0, 0, 0, 1, 1, 1], ["C0", "C1", "C2"])
    law = eval_poly(poly, sz, [t, s])
    return law.get((0, 0, 0), 0) - law.get((0, 1, 2), 0)


def martini_closed(s, t):
    return 2 * s**3 * t**3 - 3 * s**3 * t**2 - 3 * s**2 * t**3 + 3 * s**2 * t**2 + 3 * s**2 * t - 1


def crit_488(r1, r2, b, y):
    """Wedge generator: A=c(0,0), B=c(1,0), C=c(0,1)."""
    A, B, C = ("c", 0, 0), ("c", 1, 0), ("c", 0, 1)
    E = [(A, qv(0, 0, 0)), (A, qv(0, 0, 1)), (qv(1, 0, 2), B), (qv(0, 1, 3), C),
         (qv(0, 0, 0), qv(1, 0, 2)), (qv(0, 0, 1), qv(0, 1, 3)), (qv(0, 0, 0), qv(0, 0, 1))]
    poly, sz = bond_poly(E, [0, 0, 1, 1, 2, 2, 3], [A, B, C])
    law = eval_poly(poly, sz, [r1, r2, b, y])
    return law.get((0, 0, 0), 0) - law.get((0, 1, 2), 0)


def crit488_closed(r1, r2, b, y):
    return (2 * b * r1 * r2 - 1) + y * b * r2 * (1 - r1) * (b * r2 * (1 - r1) + 2 * r1)


def crit_4612(h1, h2, b, piece):
    """Generator of A(0,0): A-unit (h1,h2,b) + the 3 pieces on the facing B-square sides;
    terminals: the 3 B-centres."""
    a = ("A", 0, 0)
    eR, cR, terms = unitA(a, True)
    poly, sz = bond_poly(eR, cR, terms)
    lawA = eval_poly(poly, sz, [h1, h2, b])
    nb = nbrs(*a)
    # terms are B-corners; group them by their B-site
    pos = {v: k for k, v in enumerate(terms)}
    pieces = []
    for bs in nb:
        u1, u2 = hexa(bs)[a]
        pieces.append((pos[u1], pos[u2]))
    mu = {}
    for part, pa in lawA.items():
        for combo in itertools.product(range(5), repeat=3):
            uf = UF(9)                  # 0..5 tips, 6..8 centres
            for k in range(6):
                for k2 in range(k):
                    if part[k] == part[k2]:
                        uf.u(k, k2)
                        break
            pr = pa
            for c, ((i1, i2), o) in enumerate(zip(pieces, combo)):
                loc = (i1, i2, 6 + c)
                for x1, x2 in PIECES[o]:
                    uf.u(loc[x1], loc[x2])
                pr *= piece[o]
            hp = rgs([uf.f(6), uf.f(7), uf.f(8)])
            mu[hp] = mu.get(hp, 0) + pr
    assert sum(mu.values()) == 1
    return mu.get((0, 0, 0), 0) - mu.get((0, 1, 2), 0), mu


# ============================================================ cases
def F(x):
    return Fr(x)


CASES = {}


def case(name):
    def deco(f):
        CASES[name] = f
        return f
    return deco


def kag_case(region, p, s, t, kind):
    s, t, p = F(s), F(t), F(p)
    c = crit_martini(s, t)
    assert c == martini_closed(s, t), "BR crit != Ziff closed form"
    assert (c < 0) if kind == "lower" else (c > 0), "reference on the wrong side"
    reg = build_kagome(region, p, s, t)
    reg.kind = kind
    reg.info += "; crit = %.4e (exact sign checked, = Ziff's closed form)" % float(c)
    return reg


@case("kagR4lo")
def _():
    return kag_case("R4", "5228567/10000000", "807/1000", "21024098997/40000000000", "lower")


@case("kagR4up")
def _():
    return kag_case("R4", "657837/1250000", "4031/5000", "263333514657/500000000000", "upper")


@case("kagR4lo_fail")
def _():   # control: above the author's float optimum 0.522856744 at s = 0.807; must NOT certify
    return kag_case("R4", "5228568/10000000", "807/1000", "21024098997/40000000000", "lower")


@case("kagR4up_fail")
def _():   # control: below the author's float optimum 0.526269512 at s = 0.8062; must NOT certify
    return kag_case("R4", "2631347/5000000", "4031/5000", "263333514657/500000000000", "upper")


@case("kagR3lo")
def _():
    return kag_case("R3", "5227929/10000000", "20179/25000", "525390059541/1000000000000", "lower")


@case("kagR3up")
def _():
    return kag_case("R3", "5263239/10000000", "20147/25000", "131773502937/250000000000", "upper")


@case("kagR1lo")
def _():   # WYH 2015 reproduction (Entry 4)
    return kag_case("R1", "522394/1000000", "806921/1000000", "105141483159/200000000000", "lower")


@case("kagR1lo_fail")
def _():   # control: 0.522395 must NOT certify (Entry 4)
    return kag_case("R1", "522395/1000000", "806921/1000000", "105141483159/200000000000", "lower")


def c488(k, l, p, r1, r2, b, y, kind):
    vals = [F(v) for v in (r1, r2, b, y)]
    c = crit_488(*vals)
    assert c == crit488_closed(*vals)
    assert (c < 0) if kind == "lower" else (c > 0)
    reg = build_488(k, l, F(p), *vals)
    reg.kind = kind
    reg.info += "; crit = %.4e (exact sign checked, = closed form of Entry 7)" % float(c)
    return reg


@case("488B3x3lo")
def _():
    return c488(3, 3, "6542313/10000000", "465814580301/500000000000", "2801/3200", "1943/3200",
                "901/6400", "lower")


@case("488B3x3up")
def _():
    return c488(3, 3, "6862401/10000000", "799105218153/1000000000000", "217/256", "8823/12800",
                "4207/12800", "upper")


@case("488B3x3lo_fail")
def _():   # control: p* + 1e-7 must NOT certify
    return c488(3, 3, "6542314/10000000", "465814580301/500000000000", "2801/3200", "1943/3200",
                "901/6400", "lower")


@case("488B3x3up_fail")
def _():   # control: p* - 1e-7 must NOT certify
    return c488(3, 3, "6862400/10000000", "799105218153/1000000000000", "217/256", "8823/12800",
                "4207/12800", "upper")


@case("4612Flo_fail")
def _():   # control: p* + 1e-7 must NOT certify
    return c4612("6830314/10000000", "666816407/1000000000", "694316407/1000000000",
                 "691907698507/1000000000000", "386453/500000", "102163/1000000", "1043/20000",
                 "1043/20000", "lower")


@case("488B2x2lo")
def _():
    return c488(2, 2, "6535541/10000000", "695753463017/1000000000000", "11269/12800", "31/40",
                "39/256", "lower")


@case("488B2x2up")
def _():
    return c488(2, 2, "693017/1000000", "353931042023/500000000000", "2729/3200", "1201/1600",
                "4003/12800", "upper")


def c4612(p, h1, h2, b, al, be, g1, g2, kind):
    h1, h2, b = F(h1), F(h2), F(b)
    al, be, g1, g2 = F(al), F(be), F(g1), F(g2)
    piece = (al, be, g1, g2, 1 - al - be - g1 - g2)
    assert all(x > 0 for x in piece) and all(0 < x < 1 for x in (h1, h2, b))
    c, mu = crit_4612(h1, h2, b, piece)
    assert (c < 0) if kind == "lower" else (c > 0)
    assert all(v > 0 for v in mu.values()) and len(mu) == 5
    reg = build_4612F(F(p), h1, h2, b, piece)
    reg.kind = kind
    reg.info += "; crit = %.4e (exact, brute force over generator); mu = %s" % (
        float(c), {k: round(float(v), 6) for k, v in sorted(mu.items())})
    return reg


@case("4612Flo")
def _():
    return c4612("6830313/10000000", "666816407/1000000000", "694316407/1000000000",
                 "691907698507/1000000000000", "386453/500000", "102163/1000000", "1043/20000",
                 "1043/20000", "lower")


@case("4612Flo_v1")
def _():
    return c4612("1366033/2000000", "669941407/1000000000", "693691407/1000000000",
                 "34584493031/50000000000",
                 "96613075897286091173341359/125000000000000000000000000",
                 "23665838774691277951658641/250000000000000000000000000",
                 "13037406144494002701658641/250000000000000000000000000",
                 "13037406144494002701658641/250000000000000000000000000", "lower")


@case("kagR2lo")
def _():   # Entry 4 R2 certificate
    return kag_case("R2", "5225109/10000000", "80728/100000", "105046171207/200000000000", "lower")


@case("kagR2up")
def _():
    return kag_case("R2", "5266720/10000000", "805/1000", "21130866173/40000000000", "upper")


@case("4612sub3")
def _():   # gluing test only: the first 3 units (A,B,A) of region F, boundary = free terminals
    reg = CASES["4612Flo"]()
    reg.units = reg.units[:3]
    cnt = boundary_of([u[0] for u in reg.units], None)
    reg.boundary = cyclic([v for v, k in cnt.items() if k == 1], vxy)
    return reg


# ============================================================ output
def dec(x, digits=40):
    """Decimal string of a nonnegative Fraction, rounded to nearest at `digits` significant
    digits (relative error <= 10^(1-digits))."""
    if x == 0:
        return "0"
    e = math.floor(math.log10(x.numerator) - math.log10(x.denominator))
    while Fr(10) ** e > x:
        e -= 1
    while Fr(10) ** (e + 1) <= x:
        e += 1
    sc = digits - 1 - e
    m = x * Fr(10) ** sc
    mi = (m.numerator * 2 + m.denominator) // (2 * m.denominator)
    return "%de%d" % (mi, -sc)


def write(reg, path, K=58):
    vid_ = {}

    def g(v):
        return vid_.setdefault(v, len(vid_))
    lines = ["# " + reg.info, "KIND %s" % reg.kind, "K %d" % K,
             "B %d %s" % (len(reg.boundary), " ".join(str(g(v)) for v in reg.boundary)),
             "U %d" % len(reg.units)]
    for terms, lp, lq in reg.units:
        parts = sorted(set(lp) | set(lq))
        lines.append("T %d %s" % (len(terms), " ".join(str(g(v)) for v in terms)))
        lines.append("L %d" % len(parts))
        for pt in parts:
            lines.append("%s %s %s" % (" ".join(map(str, pt)), dec(lp.get(pt, Fr(0))),
                                       dec(lq.get(pt, Fr(0)))))
    with open(path, "w") as fh:
        fh.write("\n".join(lines) + "\n")


def selftest():
    # martini crit specialisations
    for tt in (Fr(1, 3), Fr(2, 7)):
        assert crit_martini(Fr(1), tt) == -(tt**3 - 3 * tt + 1)
    # random rational points: BR crit == closed forms
    import random
    rnd = random.Random(1)
    for _ in range(5):
        v = [Fr(rnd.randint(1, 99), 100) for _ in range(4)]
        assert crit_martini(v[0], v[1]) == martini_closed(v[0], v[1])
        assert crit_488(*v) == crit488_closed(*v)
    # (4,8^2) at y = 0: Z^2 surface 2 b r1 r2 - 1
    assert crit_488(Fr(1, 2), Fr(1), Fr(1), Fr(0)) == 0
    # (4,6,12): b = 1 and alpha = 1 (pieces join everything): triangle on the A-hexagon -> the
    # three B-centres are joined iff the A-hexagon joins its three square sides
    print("selftest OK")


def direct_law(reg):
    """Exact region laws by enumerating all tuples of unit partitions (small regions only):
    an independent check of the C gluing DP."""
    bpos = {v: i for i, v in enumerate(reg.boundary)}
    allv = sorted({v for u in reg.units for v in u[0]}, key=repr)
    idx = {v: i for i, v in enumerate(allv)}
    lists = []
    for terms, lp, lq in reg.units:
        parts = sorted(set(lp) | set(lq))
        lists.append([(pt, lp.get(pt, 0), lq.get(pt, 0), [idx[v] for v in terms]) for pt in parts])
    P, Q = {}, {}
    for combo in itertools.product(*lists):
        uf = UF(len(allv))
        pp, qq = Fr(1), Fr(1)
        for pt, a, b, ti in combo:
            pp *= a
            qq *= b
            first = {}
            for lab, x in zip(pt, ti):
                if lab in first:
                    uf.u(first[lab], x)
                else:
                    first[lab] = x
        if pp == 0 and qq == 0:
            continue
        key = rgs([uf.f(idx[v]) for v in reg.boundary])
        P[key] = P.get(key, 0) + pp
        Q[key] = Q.get(key, 0) + qq
    return P, Q


def compare_dump(case_name, dump):
    reg = CASES[case_name]()
    P, Q = direct_law(reg)
    got = {}
    for line in open(dump):
        t = line.split()
        got[tuple(int(x) for x in t[:-2])] = (float(t[-2]), float(t[-1]))
    keys = set(P) | set(Q)
    assert set(got) == {k for k in keys if P.get(k, 0) or Q.get(k, 0)}, "partition sets differ"
    err = max(max(abs(float(P.get(k, 0)) - got[k][0]), abs(float(Q.get(k, 0)) - got[k][1]))
              for k in got)
    print("%s: C gluing DP vs direct enumeration: %d partitions, max abs diff %.2e"
          % (case_name, len(got), err))
    return err


if __name__ == "__main__":
    if sys.argv[1] == "--selftest":
        selftest()
    elif sys.argv[1] == "--compare":
        compare_dump(sys.argv[2], sys.argv[3])
    else:
        reg = CASES[sys.argv[1]]()
        print(reg.info)
        write(reg, sys.argv[2])
        print("wrote", sys.argv[2], "units", len(reg.units), "boundary", len(reg.boundary))
