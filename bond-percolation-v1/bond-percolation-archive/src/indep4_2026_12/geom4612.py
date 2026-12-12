"""indep4 (2026-12): (4,6,12) lattice, B-centred T-hyperlattice reference, region F; own geometry.

Honeycomb H (edge length 1): A-sites a(m,n) = m v1 + n v2, v1 = (sqrt3, 0), v2 = (sqrt3/2, 3/2);
B-site b(m,n) = a(m,n) + (0,1).  A-site a has its B-neighbours at 90, 210, 330 degrees:
b(m,n), b(m,n-1)... computed from positions.  Every H-site s is blown up into a hexagon with
vertices s + rho (cos 60k, sin 60k), k = 0..5 (rho = 0.3); every H-edge becomes a square
(two hexagon sides + two bridges).  So (4,6,12).
Lattice units: A-unit(a) = A-hexagon (6 sides) + its 6 bridges; B-unit(b) = B-hexagon (6 sides).
Tips of a = far ends of its bridges (B-hexagon corners).
Reference (notes/entry-draft-4612-upper.md 1, notes/4612-upper-m3-2026-11-claude.md 1):
  core(a): random partition of the 6 tips of a (law x, or the bond law of the A-unit);
  piece(a,beta): random partition of {u1, u2, C_beta}, u1,u2 = the tips of a on beta;
  B-connector sides deleted.  Region F = the 6 units around one H-face: lattice = 3 A-units +
  3 B-hexagons; reference = the 3 cores + all 3 pieces of each of the 3 B-sites.
  Generator(a) = core(a) + its 3 pieces; terminals C_beta (labels A, B, C = beta at 90, 210, 330).
"""
import math, json, os, itertools
from fractions import Fraction as F
from common import bond_law, compose_law, canon, UF, is_noncrossing, Region, HERE

S3 = math.sqrt(3.0)
RHO = 0.3
V1 = (S3, 0.0)
V2 = (S3 / 2, 1.5)


def apos(m, n):
    return (m * V1[0] + n * V2[0], m * V1[1] + n * V2[1])


def bpos(m, n):
    x, y = apos(m, n)
    return (x, y + 1.0)


def site_pos(s):
    return apos(s[1], s[2]) if s[0] == "A" else bpos(s[1], s[2])


def hexv(s, k):
    return (s[0], s[1], s[2], k % 6)


def vpos(v):
    if v[0] == "C":
        return bpos(v[1], v[2])
    x, y = site_pos(v[:3])
    return (x + RHO * math.cos(math.pi * v[3] / 3), y + RHO * math.sin(math.pi * v[3] / 3))


def rnd(p):
    return (round(p[0], 6), round(p[1], 6))


def b_neighbours(m, n):
    """B-sites adjacent to A(m,n), keyed by direction 90, 210, 330"""
    out = {}
    a = apos(m, n)
    for dm in range(-2, 3):
        for dn in range(-2, 3):
            b = bpos(m + dm, n + dn)
            d = (b[0] - a[0], b[1] - a[1])
            if abs(math.hypot(*d) - 1) < 1e-9:
                ang = round(math.degrees(math.atan2(d[1], d[0]))) % 360
                out[ang] = ("B", m + dm, n + dn)
    assert sorted(out) == [90, 210, 330], out
    return out


def a_neighbours(m, n):
    out = {}
    b = bpos(m, n)
    for dm in range(-2, 3):
        for dn in range(-2, 3):
            a = apos(m + dm, n + dn)
            d = (a[0] - b[0], a[1] - b[1])
            if abs(math.hypot(*d) - 1) < 1e-9:
                ang = round(math.degrees(math.atan2(d[1], d[0]))) % 360
                out[ang] = ("A", m + dm, n + dn)
    assert sorted(out) == [30, 150, 270], out
    return out


def facing(s, ang):
    """the two hexagon vertices of site s on the side facing direction ang (degrees)"""
    return [hexv(s, k) for k in range(6) if abs(((60 * k - ang + 180) % 360) - 180) == 30]


def bridges_of(m, n):
    """the 6 bridges of A(m,n): each A-hexagon vertex on the side facing a B-neighbour is joined
    to the B-hexagon vertex lying straight ahead in that direction (parallel segments)."""
    A = ("A", m, n)
    out = []
    for ang, B in b_neighbours(m, n).items():
        u = (math.cos(math.radians(ang)), math.sin(math.radians(ang)))
        fb = facing(B, (ang + 180) % 360)
        for va in facing(A, ang):
            pa = vpos(va)
            hits = []
            for vb in fb:
                d = (vpos(vb)[0] - pa[0], vpos(vb)[1] - pa[1])
                if abs(d[0] * u[1] - d[1] * u[0]) < 1e-9 and d[0] * u[0] + d[1] * u[1] > 0:
                    hits.append(vb)
            assert len(hits) == 1
            out.append((va, hits[0], ang))
    return out


def a_unit_edges(m, n, h1, h2, b):
    A = ("A", m, n)
    es = []
    sq = set()
    for ang in (90, 210, 330):
        f = facing(A, ang)
        sq.add(frozenset(f))
    for k in range(6):
        e = (hexv(A, k), hexv(A, k + 1))
        es.append((e[0], e[1], h1 if frozenset(e) in sq else h2))
    for va, vb, ang in bridges_of(m, n):
        es.append((va, vb, b))
    return es


def tips(m, n):
    """tips of A(m,n) keyed by B direction: [(vertex, ...), ...] in counter-clockwise order about a"""
    out = {}
    for va, vb, ang in bridges_of(m, n):
        out.setdefault(ang, []).append(vb)
    a = apos(m, n)
    for ang in out:
        out[ang].sort(key=lambda v: math.atan2(vpos(v)[1] - a[1], vpos(v)[0] - a[0]) % (2 * math.pi))
        # within one side: counter-clockwise about a (the side straddles at most one wrap; 330 side fixed below)
    s = out[330]
    angs = [math.degrees(math.atan2(vpos(v)[1] - a[1], vpos(v)[0] - a[0])) % 360 for v in s]
    if angs[1] - angs[0] > 180:
        out[330] = [s[1], s[0]]
    return out


def b_unit_edges(m, n, p):
    B = ("B", m, n)
    return [(hexv(B, k), hexv(B, k + 1), p) for k in range(6)]


def lattice_faces_check(R=5):
    adj = {}
    for m in range(-R, R + 1):
        for n in range(-R, R + 1):
            for e in a_unit_edges(m, n, 1, 1, 1) + b_unit_edges(m, n, 1):
                adj.setdefault(e[0], set()).add(e[1])
                adj.setdefault(e[1], set()).add(e[0])
    P = {v: vpos(v) for v in adj}
    ang = {v: sorted(nb, key=lambda w: math.atan2(P[w][1] - P[v][1], P[w][0] - P[v][0])) for v, nb in adj.items()}

    def face(u, v):
        start = (u, v)
        L = 0
        for _ in range(30):
            nb = ang[v]
            w = nb[(nb.index(u) - 1) % len(nb)]
            u, v = v, w
            L += 1
            if (u, v) == start:
                return L
        return None
    cnt = bad = 0
    for v in adj:
        if math.hypot(*P[v]) > 4.0:
            continue
        cnt += 1
        if len(adj[v]) != 3 or sorted(face(w, v) for w in adj[v]) != [4, 6, 12]:
            bad += 1
    return cnt, bad


# ------------------------------------------------------------------ region F
F_A = [("A", 0, 0), ("A", 1, 0), ("A", 0, 1)]


def region_F_sites(dm=0, dn=0):
    """the 6 H-sites around the face with centre apos(0,0) + (cos 30, sin 30), translated by dm v1 + dn v2"""
    c = (apos(0, 0)[0] + S3 / 2, 0.5)
    sites = []
    for m in range(-2, 4):
        for n in range(-2, 4):
            for kind, pos in (("A", apos(m, n)), ("B", bpos(m, n))):
                if abs(math.hypot(pos[0] - c[0], pos[1] - c[1]) - 1) < 1e-9:
                    sites.append((kind, m, n))
    assert len(sites) == 6
    sites.sort(key=lambda s: math.atan2(site_pos(s)[1] - c[1], site_pos(s)[0] - c[0]) % (2 * math.pi))
    return [(k, m + dm, n + dn) for k, m, n in sites], (c[0] + dm * V1[0] + dn * V2[0], c[1] + dm * V1[1] + dn * V2[1])


TRANSL = [(a, b) for a in range(-4, 5) for b in range(-4, 5) if (a - b) % 3 == 0]  # Lambda_3: m = n mod 3


def lattice_cells_of(sites, p):
    cells = []
    for s in sites:
        if s[0] == "A":
            cells.append(("Aunit", s, a_unit_edges(s[1], s[2], p, p, p)))
        else:
            cells.append(("Bhex", s, b_unit_edges(s[1], s[2], p)))
    return cells


def ref_cells_of(sites):
    """reference cells as vertex sets: core(a) on tips; piece(a,beta) on u1,u2,C_beta for beta in region"""
    cells = []
    for s in sites:
        if s[0] == "A":
            t = tips(s[1], s[2])
            cells.append(("core", s, [v for ang in (90, 210, 330) for v in t[ang]]))
        else:
            for ang, A in a_neighbours(s[1], s[2]).items():
                t = tips(A[1], A[2])
                back = {v: k for k, v in b_neighbours(A[1], A[2]).items()}[s]
                cells.append(("piece", (A, s), t[back] + [("C", s[1], s[2])]))
    return cells


def tiling_check():
    """translates of F by Lambda_3: lattice edges / reference cells disjoint, cover a window,
    shared vertices = boundary, identical for lattice and reference."""
    res = {}
    for kind in ("lat", "ref"):
        owner = {}
        vown = {}
        for (a, b) in TRANSL:
            sites, _ = region_F_sites(a, b)
            if kind == "lat":
                items = [frozenset(e[:2]) for _, _, es in lattice_cells_of(sites, 1) for e in es]
                vsets = [set(e[:2]) for _, _, es in lattice_cells_of(sites, 1) for e in es]
            else:
                cs = ref_cells_of(sites)
                items = [(c[0], c[1]) for c in cs]
                vsets = [set(c[2]) for c in cs]
            for it, vs in zip(items, vsets):
                assert it not in owner, "translates overlap (%s)" % kind
                owner[it] = (a, b)
                for v in vs:
                    vown.setdefault(v, set()).add((a, b))
        sites0, _ = region_F_sites(0, 0)
        mine = {v for v, s in vown.items() if (0, 0) in s}
        bnd = {v for v in mine if len(vown[v]) > 1}
        res[kind] = (bnd, owner, vown)
    # coverage: every lattice edge / reference cell near the origin is owned
    miss = 0
    for m in range(-1, 3):
        for n in range(-1, 3):
            for e in a_unit_edges(m, n, 1, 1, 1) + b_unit_edges(m, n, 1):
                if frozenset(e[:2]) not in res["lat"][1]:
                    miss += 1
            for c in ref_cells_of([("A", m, n), ("B", m, n)]):
                if (c[0], c[1]) not in res["ref"][1]:
                    miss += 1
    return res["lat"][0], res["ref"][0], miss


def generator_check(R=3):
    """reference cells = disjoint union of generators core(a)+pieces(a,.); non-terminal vertices
    in one generator only; each C_beta in exactly 3 generators; each cell in one region."""
    gv = {}
    cellgen = {}
    for m in range(-R, R + 1):
        for n in range(-R, R + 1):
            A = ("A", m, n)
            t = tips(m, n)
            vs = set(v for ang in t for v in t[ang])
            cellgen[("core", A)] = A
            for ang, B in b_neighbours(m, n).items():
                vs.add(("C", B[1], B[2]))
                key = ("piece", (A, B))
                assert key not in cellgen
                cellgen[key] = A
            gv[A] = vs
    vg = {}
    for g, vs in gv.items():
        for v in vs:
            vg.setdefault(v, set()).add(g)
    bad = [v for v, gs in vg.items() if len(gs) > 1 and v[0] != "C"]
    inner_c = [("C", m, n) for m in range(-R + 2, R - 1) for n in range(-R + 2, R - 1)]
    c3 = all(len(vg[c]) == 3 for c in inner_c)
    # hyperedges: the three B-sites around each A-site; they must all be translates of one triangle
    shapes = set()
    for m in range(-1, 2):
        for n in range(-1, 2):
            bn = b_neighbours(m, n)
            a = apos(m, n)
            shapes.add(tuple(sorted(rnd((bpos(B[1], B[2])[0] - a[0], bpos(B[1], B[2])[1] - a[1])) for B in bn.values())))
    return dict(noncentre_shared=len(bad), centres_in_3=c3, hyperedge_shapes=len(shapes))


def cyclic_boundary(bnd, centre):
    return sorted(bnd, key=lambda v: math.atan2(vpos(v)[1] - centre[1], vpos(v)[0] - centre[0]) % (2 * math.pi))


# ------------------------------------------------------------------ laws
PIECE_SETS = [(0, 0, 0), (0, 0, 1), (0, 1, 0), (0, 1, 1), (0, 1, 2)]  # RGS on (u1, u2, C)


def piece_law(alpha, beta, g1, g2, reading):
    """law on RGS over (u1, u2, C): alpha = all joined, beta = {u1 u2 | C},
    g1/g2 = one tip joined to C, eps = all separate.  reading 'a': g1 = {u1 C | u2};
    reading 'b': g1 = {u2 C | u1}.  u1 = first tip counter-clockwise about the A-site."""
    eps = 1 - alpha - beta - g1 - g2
    assert min(alpha, beta, g1, g2, eps) >= 0
    if reading == "a":
        L = {(0, 0, 0): alpha, (0, 0, 1): beta, (0, 1, 0): g1, (0, 1, 1): g2, (0, 1, 2): eps}
    else:
        L = {(0, 0, 0): alpha, (0, 0, 1): beta, (0, 1, 0): g2, (0, 1, 1): g1, (0, 1, 2): eps}
    return {k: v for k, v in L.items() if v}


def graph_piece_law(r, y):
    """arms C-u1, C-u2 (prob r) and side u1-u2 (prob y), by brute force"""
    u1, u2, C = "u1", "u2", "C"
    return bond_law([u1, u2, C], [(C, u1, r), (C, u2, r), (u1, u2, y)], [u1, u2, C])


def core_bond_law(h1, h2, b):
    es = a_unit_edges(0, 0, h1, h2, b)
    t = tips(0, 0)
    tl = [v for ang in (90, 210, 330) for v in t[ang]]
    verts = sorted({v for e in es for v in e[:2]})
    return bond_law(verts, es, tl), tl


def transport_x(xlaw_by_pos, m, n):
    """core law at A(m,n): xlaw_by_pos maps tuple of tip positions (relative to the A-site,
    in a fixed order) -> {rgs: prob}.  Returns (tip vertex list, law)."""
    order_pos, law = xlaw_by_pos
    a = apos(m, n)
    t = tips(m, n)
    tl = [v for ang in (90, 210, 330) for v in t[ang]]
    byp = {rnd((vpos(v)[0] - a[0], vpos(v)[1] - a[1])): v for v in tl}
    verts = [byp[rnd(p)] for p in order_pos]
    return verts, law


def generator_law(core_verts, core_law, m, n, plaw):
    """law of the partition of (C_90, C_210, C_330) for generator A(m,n)"""
    t = tips(m, n)
    bn = b_neighbours(m, n)
    parts = [(tuple(core_verts), core_law)]
    for ang in (90, 210, 330):
        B = bn[ang]
        parts.append((tuple(t[ang] + [("C", B[1], B[2])]), plaw))
    terms = [("C", bn[a][1], bn[a][2]) for a in (90, 210, 330)]
    return compose_law(parts, terms)


def mu_named(gl):
    nm = {(0, 0, 0): "ABC", (0, 0, 1): "AB|C", (0, 1, 0): "AC|B", (0, 1, 1): "BC|A", (0, 1, 2): "none"}
    return [(nm[k], gl.get(k, F(0))) for k in PIECE_SETS]


def build_region_F(kind, p=None, core=None, plaw=None):
    """kind 'lat': bond p.  kind 'ref': core = ('x', xlaw_by_pos) or ('bond', (h1,h2,b)); plaw on (u1,u2,C)."""
    sites, centre = region_F_sites(0, 0)
    blat, bref, miss = tiling_check() if not hasattr(build_region_F, "_tc") else build_region_F._tc
    build_region_F._tc = (blat, bref, miss)
    assert blat == bref and miss == 0
    cyc = cyclic_boundary(blat, centre)
    cells = []
    cache = {}
    for s in sites:
        if kind == "lat":
            if s[0] == "A":
                es = a_unit_edges(s[1], s[2], p, p, p)
                t = tips(s[1], s[2])
                tl = [v for ang in (90, 210, 330) for v in t[ang]]
                if "A" not in cache:
                    e0 = a_unit_edges(0, 0, p, p, p)
                    t0 = tips(0, 0)
                    tl0 = [v for ang in (90, 210, 330) for v in t0[ang]]
                    cache["A"] = bond_law(sorted({v for e in e0 for v in e[:2]}), e0, tl0)
                cells.append((tuple(tl), cache["A"]))
            else:
                vs = [hexv(s, k) for k in range(6)]
                if "B" not in cache:
                    e0 = b_unit_edges(0, 0, p)
                    cache["B"] = bond_law([hexv(("B", 0, 0), k) for k in range(6)], e0, [hexv(("B", 0, 0), k) for k in range(6)])
                cells.append((tuple(vs), cache["B"]))
        else:
            if s[0] == "A":
                if core[0] == "x":
                    vs, law = transport_x(core[1], s[1], s[2])
                else:
                    law0, tl0 = core_bond_law(*core[1])
                    t = tips(s[1], s[2])
                    vs = [v for ang in (90, 210, 330) for v in t[ang]]
                    law = law0
                cells.append((tuple(vs), law))
            else:
                pieces = []
                for ang, A in a_neighbours(s[1], s[2]).items():
                    t = tips(A[1], A[2])
                    back = {v: k for k, v in b_neighbours(A[1], A[2]).items()}[s]
                    pieces.append((tuple(t[back] + [("C", s[1], s[2])]), plaw))
                corners = [hexv(s, k) for k in range(6)]
                if "B" not in cache:
                    cache["B"] = compose_law(pieces, corners)
                cells.append((tuple(corners), compose_law(pieces, corners)))
    return Region(cyc, cells, name="F-" + kind)


# ------------------------------------------------------------------ certificate cases
RES = os.path.join(HERE, "..", "..", "results")


def load_json_core():
    d = json.load(open(os.path.join(RES, "m3_4612", "cert_F_core_7079776.json")))
    xden = int(d["x_den"])
    xs = [int(v) for v in d["x_num"]]
    assert sum(xs) == xden
    law = {}
    for part, xv in zip(d["parts"], xs):
        if xv:
            law[canon(part)] = law.get(canon(part), 0) + F(xv, xden)
    order_pos = [tuple(p) for p in d["tips_xy"]]
    piece = [F(v) for v in d["piece"]]
    return d, (order_pos, law), piece


CASES = {
    "4612_F_lower": dict(lat="4612", side="lower", p=F(6830313, 10 ** 7),
                         core=("bond", (F(666816407, 10 ** 9), F(694316407, 10 ** 9), F(691907698507, 10 ** 12))),
                         piece=(F(386453, 500000), F(102163, 10 ** 6), F(1043, 20000), F(1043, 20000)),
                         src="results/4612_F2_run38834161520.txt line 80 (Fl_full CERT line); lab crit printed -2.236e-12",
                         ctrl=[F(1, 10 ** 7)]),
    "4612_F_upper": dict(lat="4612", side="upper", p=F(221243, 312500), core="json", piece="json",
                         src="results/m3_4612/cert_F_core_7079776.json (x law, tips_xy, piece law, crit, mu)",
                         ctrl=[F(1, 10 ** 7)]),
}


def reference_from_case(c):
    """returns crit, mu list, reference Region, description lines"""
    desc = []
    if c["core"] == "json":
        d, xl, piece = load_json_core()
        core = ("x", xl)
        desc.append("core law x: %d partitions of the 6 tips with positive mass (json, denominator 10^12); tips mapped by tips_xy" % len(xl[1]))
        desc.append("piece law (alpha, beta, gamma1, gamma2) = (%s), eps = %s" % (", ".join(map(str, piece)), 1 - sum(piece)))
        jcrit = F(d["crit"])
        jmu = {k: F(v) for k, v in d["mu"].items()}
    else:
        core = c["core"]
        piece = c["piece"]
        desc.append("core: bond A-unit, h1 (A-square sides) = %s, h2 (A-connectors) = %s, b (bridges) = %s" % core[1])
        desc.append("piece law (alpha, beta, gamma1, gamma2) = (%s), eps = %s" % (", ".join(map(str, piece)), 1 - sum(piece)))
        jcrit = None
        jmu = None
    # core law at A(0,0) and the x-law non-crossing check
    if core[0] == "x":
        cv, cl = transport_x(core[1], 0, 0)
    else:
        cl, cv = core_bond_law(*core[1])
    a = apos(0, 0)
    ccw = sorted(range(6), key=lambda i: math.atan2(vpos(cv[i])[1] - a[1], vpos(cv[i])[0] - a[0]) % (2 * math.pi))
    ncok = all(is_noncrossing(canon([r[i] for i in ccw])) for r in cl)
    desc.append("core law: every partition non-crossing in the tips' counter-clockwise order: %s" % ncok)
    assert ncok
    if core[0] == "bond":
        h1, h2, bb = core[1]
        cls, cvs = core_bond_law(h2, h1, bb)
        gls = generator_law(cvs, cls, 0, 0, piece_law(*piece, "a"))
        desc.append("convention test: with h1 and h2 swapped crit would be %.6e (the lab log prints the unswapped value)" % float(gls.get((0, 0, 0), 0) - gls.get((0, 1, 2), 0)))
    force = os.environ.get("INDEP4_PIECE_READING")
    chosen = None
    for reading in ("a", "b"):
        pl = piece_law(*piece, reading)
        gl = generator_law(cv, cl, 0, 0, pl)
        crit = gl.get((0, 0, 0), 0) - gl.get((0, 1, 2), 0)
        mu = mu_named(gl)
        match = None
        if jmu is not None:
            match = all(jmu[k] == v for k, v in mu) and crit == jcrit
        desc.append("piece reading %s (%s): crit = %.6e%s" % (reading, "gamma1 = {u1,C|u2}, u1 first ccw about the A-site" if reading == "a" else "gamma1 = {u2,C|u1}, i.e. u1 first ccw about C_beta",
                                                          float(crit), "" if match is None else ("; crit and all five mu EQUAL the json exactly" if match else "; differs from the json")))
        if (force is None and (jmu is None or match)) or force == reading:
            if chosen is None:
                chosen = (reading, crit, mu, pl)
    if chosen is None:
        raise RuntimeError("no piece reading reproduces the json mu")
    reading, crit, mu, pl = chosen
    desc.append("using piece reading %s%s" % (reading, " (forced by INDEP4_PIECE_READING)" if force else ""))
    reg = build_region_F("ref", core=core, plaw=pl)
    return crit, mu, reg, desc
