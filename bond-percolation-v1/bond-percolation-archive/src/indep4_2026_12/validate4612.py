"""indep4 (2026-12): validation of the (4,6,12) geometry, generator crit and region-F gluing."""
import random, math
from fractions import Fraction as F
from common import *
import geom4612 as H


def run():
    log("== (4,6,12) geometry")
    cnt, bad = H.lattice_faces_check()
    log("  lattice faces: %d inner vertices checked, %d not of type (4,6,12)" % (cnt, bad))
    assert bad == 0 and cnt > 100
    gc = H.generator_check()
    log("  reference = disjoint union of generators core(a)+3 pieces:", gc)
    assert gc["noncentre_shared"] == 0 and gc["centres_in_3"] and gc["hyperedge_shapes"] == 1
    bl, br, miss = H.tiling_check()
    sites, c = H.region_F_sites()
    log("  region F sites (cyclic about the face centre):", sites)
    log("  F translates by Lambda_3 = {m v1 + n v2 : m = n mod 3}: lattice edges and reference cells disjoint, window covered (missing %d); boundary n = %d (lattice) / %d (reference), equal: %s" % (miss, len(bl), len(br), bl == br))
    assert bl == br and miss == 0 and len(bl) == 12
    log("== generator crit sanity checks")
    rnd = random.Random(3)
    for _ in range(4):
        h1, h2, b, r, y = [F(rnd.randint(1, 99), 100) for _ in range(5)]
        gp = H.graph_piece_law(r, y)
        form = {(0, 0, 0): r * r + 2 * r * (1 - r) * y, (0, 0, 1): (1 - r) ** 2 * y, (0, 1, 0): r * (1 - r) * (1 - y),
                (0, 1, 1): r * (1 - r) * (1 - y), (0, 1, 2): (1 - r) ** 2 * (1 - y)}
        assert gp == {k: v for k, v in form.items() if v}
        # h1 = h2 = 1: honeycomb with Wheatstone reliability q (b, b, r, r; y)
        cl, cv = H.core_bond_law(F(1), F(1), b)
        gl = H.generator_law(cv, cl, 0, 0, gp)
        crit = gl.get((0, 0, 0), 0) - gl.get((0, 1, 2), 0)
        wl = bond_law(["A", "u1", "u2", "C"], [("A", "u1", b), ("A", "u2", b), ("u1", "C", r), ("u2", "C", r), ("u1", "u2", y)], ["A", "C"])
        q = wl[(0, 0)]
        assert crit == -(q ** 3 - 3 * q ** 2 + 1)
        # b = r = 1: triangle on the connectors, -(h2^3 - 3 h2 + 1)
        cl, cv = H.core_bond_law(h1, h2, F(1))
        gl = H.generator_law(cv, cl, 0, 0, H.graph_piece_law(F(1), y))
        crit = gl.get((0, 0, 0), 0) - gl.get((0, 1, 2), 0)
        assert crit == -(h2 ** 3 - 3 * h2 + 1)
    log("  graph pieces = (alpha, beta, gamma, gamma) formula of the notes; h1=h2=1 gives -(q^3-3q^2+1) (honeycomb, q = Wheatstone reliability); b=r=1 gives -(h2^3-3h2+1) (triangular); exact, 4 random points each")
    log("== region F law: unit cells vs bond / piece cells (exact)")
    p = F(6830313, 10 ** 7)
    A = H.build_region_F("lat", p)
    la, Da, _ = region_law(A, "v46a")
    # bond cells: every edge its own cell, same cyclic unit order
    cells = []
    for s in H.region_F_sites()[0]:
        es = H.a_unit_edges(s[1], s[2], p, p, p) if s[0] == "A" else H.b_unit_edges(s[1], s[2], p)
        for u, v, pr in es:
            cells.append(((u, v), {(0, 0): pr, (0, 1): 1 - pr}))
    lb, Db, _ = region_law(Region(A.boundary, cells), "v46b")
    assert {k: F(int(v), int(Da)) for k, v in la.items()} == {k: F(int(v), int(Db)) for k, v in lb.items()}
    assert all(is_noncrossing(unpack(k, 12)) for k in la)
    log("  lattice F at p=0.6830313: %d partitions; unit cells == 54 bond cells exactly; all non-crossing" % len(la))
    core = ("bond", (F(2, 3), F(7, 10), F(69, 100)))
    pl = H.piece_law(F(77, 100), F(1, 10), F(3, 50), F(1, 25), "a")
    Q1 = H.build_region_F("ref", core=core, plaw=pl)
    q1, D1, _ = region_law(Q1, "v46c")
    cells = []
    sites = H.region_F_sites()[0]
    for s in sites:
        if s[0] == "A":
            cl, _ = H.core_bond_law(*core[1])
            t = H.tips(s[1], s[2])
            cells.append((tuple(v for ang in (90, 210, 330) for v in t[ang]), cl))
        else:
            for ang, Aa in H.a_neighbours(s[1], s[2]).items():
                t = H.tips(Aa[1], Aa[2])
                back = {v: k for k, v in H.b_neighbours(Aa[1], Aa[2]).items()}[s]
                cells.append((tuple(t[back] + [("C", s[1], s[2])]), pl))
    q2, D2, _ = region_law(Region(Q1.boundary, cells), "v46d")
    assert {k: F(int(v), int(D1)) for k, v in q1.items()} == {k: F(int(v), int(D2)) for k, v in q2.items()}
    assert all(is_noncrossing(unpack(k, 12)) for k in q1)
    log("  reference F (asymmetric test pieces): %d partitions; composed B-cells == separate 3-terminal pieces with C_beta in the DP, exactly; all non-crossing" % len(q1))
    # brute force on a sub-region: one A-unit + one adjacent B-hexagon (18 bonds)
    pp = F(7, 10)
    es = H.a_unit_edges(0, 0, pp, pp, pp) + H.b_unit_edges(0, 0, pp)
    t = H.tips(0, 0)
    term = [v for ang in (210, 330) for v in t[ang]] + [H.hexv(("B", 0, 0), k) for k in (0, 1, 2, 3)]
    verts = sorted({v for e in es for v in e[:2]})
    bf = bond_law(verts, es, term)
    cl = [(tuple(v for ang in (90, 210, 330) for v in t[ang]), bond_law(sorted({v for e in H.a_unit_edges(0, 0, pp, pp, pp) for v in e[:2]}), H.a_unit_edges(0, 0, pp, pp, pp), [v for ang in (90, 210, 330) for v in t[ang]])),
          (tuple(H.hexv(("B", 0, 0), k) for k in range(6)), bond_law([H.hexv(("B", 0, 0), k) for k in range(6)], H.b_unit_edges(0, 0, pp), [H.hexv(("B", 0, 0), k) for k in range(6)]))]
    g, Dg, _ = region_law(Region(term, cl), "v46e")
    assert {k: F(int(v), int(Dg)) for k, v in g.items()} == {pack(r): v for r, v in bf.items()}
    log("  A-unit + adjacent B-hexagon (18 bonds, 8 terminals): glue == brute force over 2^18 bond states, exact")
