"""indep4 (2026-12): (4,8^2) lattice, wedge-T reference, regions BkxL, own geometry checks.

Coordinates are integers (scaled by 4).  Square of v=(i,j): corners
E=(4i+1,4j), N=(4i,4j+1), W=(4i-1,4j), S=(4i,4j-1); bridges E_v--W_{v+e1}, N_v--S_{v+e2}.
Unit(v) of the lattice = 4 square sides + E- and N-bridge, all bonds at p.
Reference unit(v): centre c_v=(4i,4j); arms c-E, c-N with prob r1; c-W, c-S with r2;
the E-N side with prob y; E- and N-bridge with prob b.  (Entry 7 / lab notes 1.3)
Generator (hyperedge of T) with apex v: arms E_v, N_v, side E_v N_v, bridges E_v, N_v,
arm W_{v+e1}, arm S_{v+e2}; terminals A=c_v, B=c_{v+e1}, C=c_{v+e2}.
"""
import math, itertools
from fractions import Fraction as F
from common import bond_law, canon, UF, is_noncrossing, Region


def corners(i, j):
    return dict(E=(4 * i + 1, 4 * j), N=(4 * i, 4 * j + 1), W=(4 * i - 1, 4 * j), S=(4 * i, 4 * j - 1))


def lattice_unit(i, j, p):
    c = corners(i, j)
    cE = corners(i + 1, j)
    cN = corners(i, j + 1)
    return [(c["E"], c["N"], p), (c["N"], c["W"], p), (c["W"], c["S"], p), (c["S"], c["E"], p),
            (c["E"], cE["W"], p), (c["N"], cN["S"], p)]


def ref_unit(i, j, r1, r2, b, y):
    c = corners(i, j)
    ctr = (4 * i, 4 * j)
    cE = corners(i + 1, j)
    cN = corners(i, j + 1)
    return [(ctr, c["E"], r1), (ctr, c["N"], r1), (ctr, c["W"], r2), (ctr, c["S"], r2),
            (c["E"], c["N"], y), (c["E"], cE["W"], b), (c["N"], cN["S"], b)]


def unit_terminals(i, j):
    """vertices of unit (i,j) that can be shared with other units: W, S, W_{i+1,j}, S_{i,j+1}"""
    c = corners(i, j)
    return (c["W"], c["S"], corners(i + 1, j)["W"], corners(i, j + 1)["S"])


def gen_edges(i, j, r1, r2, b, y):
    """wedge generator with apex (i,j), built from the reference units' edges"""
    own = ref_unit(i, j, r1, r2, b, y)
    keep = [e for e in own if not (e[0] == (4 * i, 4 * j) and e[1] in (corners(i, j)["W"], corners(i, j)["S"]))]
    eW = [e for e in ref_unit(i + 1, j, r1, r2, b, y) if e[0] == (4 * i + 4, 4 * j) and e[1] == corners(i + 1, j)["W"]]
    eS = [e for e in ref_unit(i, j + 1, r1, r2, b, y) if e[0] == (4 * i, 4 * j + 4) and e[1] == corners(i, j + 1)["S"]]
    assert len(keep) == 5 and len(eW) == 1 and len(eS) == 1
    return keep + eW + eS, ((4 * i, 4 * j), (4 * i + 4, 4 * j), (4 * i, 4 * j + 4))


def crit_bruteforce(r1, r2, b, y):
    edges, (A, B, C) = gen_edges(0, 0, r1, r2, b, y)
    verts = sorted({v for e in edges for v in e[:2]})
    law = bond_law(verts, edges, [A, B, C])
    return law.get((0, 0, 0), 0) - law.get((0, 1, 2), 0), law


def crit_closed(r1, r2, b, y):
    return (2 * b * r1 * r2 - 1) + y * b * r2 * (1 - r1) * (b * r2 * (1 - r1) + 2 * r1)


# ------------------------------------------------------------------ regions
def region_units(k, l):
    return [(i, j) for i in range(k) for j in range(l)]


def boundary_of(k, l, kind, ntr=2):
    """vertices of region (0,0) shared with some other translate, computed on a window of
    translates by (k a, l b), |a|,|b| <= ntr.  Also checks edge-disjointness."""
    owner = {}
    vown = {}
    for a in range(-ntr, ntr + 1):
        for bb in range(-ntr, ntr + 1):
            for (i, j) in region_units(k, l):
                I, J = i + k * a, j + l * bb
                es = lattice_unit(I, J, 1) if kind == "lat" else ref_unit(I, J, 1, 1, 1, 1)
                for e in es:
                    key = frozenset(e[:2])
                    assert key not in owner, "translates not edge-disjoint"
                    owner[key] = (a, bb)
                    for v in e[:2]:
                        vown.setdefault(v, set()).add((a, bb))
    mine = {v for v, s in vown.items() if (0, 0) in s}
    bnd = {v for v in mine if len(vown[v]) > 1}
    return bnd, owner, vown


def cyclic_order(bnd):
    cx = sum(v[0] for v in bnd) / len(bnd)
    cy = sum(v[1] for v in bnd) / len(bnd)
    return sorted(bnd, key=lambda v: math.atan2(v[1] - cy, v[0] - cx))


def lattice_faces_check(R=6):
    """independent check that the union of lattice units is (4,8^2): every vertex in the inner
    window has degree 3 and its three faces (from the planar embedding) are 4, 8, 8."""
    adj = {}
    for i in range(-R, R):
        for j in range(-R, R):
            for e in lattice_unit(i, j, 1):
                adj.setdefault(e[0], set()).add(e[1])
                adj.setdefault(e[1], set()).add(e[0])
    ang = {v: sorted(nb, key=lambda w: math.atan2(w[1] - v[1], w[0] - v[0])) for v, nb in adj.items()}

    def face(u, v):  # walk: at v turn to the next neighbour clockwise after u
        L = [u]
        start = (u, v)
        for _ in range(40):
            nb = ang[v]
            k = nb.index(u)
            w = nb[(k - 1) % len(nb)]
            u, v = v, w
            L.append(u)
            if (u, v) == start:
                return len(L) - 1
        return None
    bad = 0
    cnt = 0
    for v in adj:
        if max(abs(v[0]), abs(v[1])) > 4 * (R - 3):
            continue
        cnt += 1
        if len(adj[v]) != 3:
            bad += 1
            continue
        sizes = sorted(face(w, v) for w in adj[v])
        if sizes != [4, 8, 8]:
            bad += 1
    return cnt, bad


def reference_generator_check(R=5):
    """reference edges = disjoint union of generator copies; generators share only centres;
    each centre lies in exactly 3 generators; hyperedges {v, v+e1, v+e2} (= T)."""
    all_ref = {}
    for i in range(-R, R):
        for j in range(-R, R):
            for e in ref_unit(i, j, 1, 1, 1, 1):
                all_ref[frozenset(e[:2])] = (i, j)
    gen_of = {}
    gverts = {}
    for i in range(-R, R - 1):
        for j in range(-R, R - 1):
            es, terms = gen_edges(i, j, 1, 1, 1, 1)
            for e in es:
                key = frozenset(e[:2])
                assert key not in gen_of, "edge in two generators"
                gen_of[key] = (i, j)
            gverts[(i, j)] = ({v for e in es for v in e[:2]}, terms)
    inner = [k for k, (i, j) in all_ref.items() if -R + 2 <= i < R - 3 and -R + 2 <= j < R - 3]
    missing = sum(1 for k in inner if k not in gen_of)
    vg = {}
    for g, (vs, terms) in gverts.items():
        for v in vs:
            vg.setdefault(v, set()).add(g)
    bad_share = 0
    for v, gs in vg.items():
        if len(gs) > 1 and not (v[0] % 4 == 0 and v[1] % 4 == 0):
            bad_share += 1
    centres_ok = all(len(vg.get((4 * i, 4 * j), ())) == 3 for i in range(-R + 2, R - 3) for j in range(-R + 2, R - 3))
    return dict(inner_edges=len(inner), missing=missing, noncentre_shared=bad_share, centres_in_3=centres_ok)


def build_region(k, l, kind, params, order="col"):
    """Region with unit-level cells (exact unit laws by brute force over unit bonds)."""
    bnd, _, _ = boundary_of(k, l, kind)
    cyc = cyclic_order(bnd)
    units = region_units(k, l)
    if order == "col":
        units = sorted(units, key=lambda u: (u[0], u[1]))
    else:
        units = sorted(units, key=lambda u: (u[1], u[0]))
    cells = []
    cache = {}
    for (i, j) in units:
        terms = unit_terminals(i, j)
        if kind == "lat":
            es = lattice_unit(i, j, params)
        else:
            es = ref_unit(i, j, *params)
        # translate to the origin for caching the law
        key = "u"
        if key not in cache:
            es0 = lattice_unit(0, 0, params) if kind == "lat" else ref_unit(0, 0, *params)
            verts0 = sorted({v for e in es0 for v in e[:2]})
            cache[key] = bond_law(verts0, es0, list(unit_terminals(0, 0)))
        cells.append((terms, cache[key]))
    return Region(cyc, cells, name="B%dx%d-%s" % (k, l, kind))


def build_region_bonds(k, l, kind, params, order="row"):
    """Same region with every bond its own 2-terminal cell (cross-check of the unit level)."""
    bnd, _, _ = boundary_of(k, l, kind)
    cyc = cyclic_order(bnd)
    units = sorted(region_units(k, l), key=(lambda u: (u[1], u[0])) if order == "row" else (lambda u: u))
    cells = []
    for (i, j) in units:
        es = lattice_unit(i, j, params) if kind == "lat" else ref_unit(i, j, *params)
        for a, b, pr in es:
            law = {(0, 0): pr, (0, 1): 1 - pr} if pr not in (0, 1) else ({(0, 0): F(1)} if pr == 1 else {(0, 1): F(1)})
            cells.append(((a, b), law))
    return Region(cyc, cells, name="B%dx%d-%s-bonds" % (k, l, kind))


def region_edges(k, l, kind, params):
    es = []
    for (i, j) in region_units(k, l):
        es += lattice_unit(i, j, params) if kind == "lat" else ref_unit(i, j, *params)
    return es
