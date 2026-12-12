"""Independent check of the region laws: element-by-element frontier DP over the whole region
(no unit-level gluing), exact integers. Elements: bonds (2 states) or sides (5 states)."""
import sys, time
from fractions import Fraction as F
from collections import defaultdict
from laws import (REGION, unit_graph, boundary_order, side_corners, U_of_point, SIDE_PARTS, read_q,
                  lattice_unit_law, ref_unit_law, region_law, lab)
import math

def frontier_dp(elements, bnd):
    """elements: list of (verts tuple, [(partition tuple over verts, int weight)]). Returns law over bnd."""
    last = {}
    for t, (vs, _) in enumerate(elements):
        for v in vs:
            last[v] = t
    bset = set(bnd)
    active = []                      # ordered list of active vertices
    states = {(): 1}
    for t, (vs, sts) in enumerate(elements):
        new_active = active + [v for v in vs if v not in active]
        pos = {v: i for i, v in enumerate(new_active)}
        keep = [v for v in new_active if v in bset or last[v] > t]
        kidx = [pos[v] for v in keep]
        out = defaultdict(int)
        n = len(new_active)
        for st, w in states.items():
            base = list(st) + [len(st) + 100 + i for i in range(n - len(st))]
            for sp, sw in sts:
                if sw == 0:
                    continue
                lab_ = base[:]
                # merge classes per side partition
                for x in range(len(vs)):
                    for y in range(x + 1, len(vs)):
                        if sp[x] == sp[y]:
                            a, b = lab_[pos[vs[x]]], lab_[pos[vs[y]]]
                            if a != b:
                                lab_ = [a if c == b else c for c in lab_]
                m = {}
                key = tuple(m.setdefault(lab_[i], len(m)) for i in kidx)
                out[key] += w * sw
        states = dict(out)
        active = keep
    # reorder to bnd order
    assert set(active) == bset
    perm = [active.index(v) for v in bnd]
    res = defaultdict(int)
    for st, w in states.items():
        m = {}
        res[tuple(m.setdefault(st[i], len(m)) for i in perm)] += w
    return dict(res)

def lattice_elements(p):
    a, b = p.numerator, p.denominator
    els = []
    for z in REGION:
        es, _, _ = unit_graph(z)
        for (u, v) in es:
            els.append(((u, v), [((0, 1), b - a), ((0, 0), a)]))
    return els

def ref_elements(qn):
    els = []
    for z in REGION:
        for U in U_of_point(z):
            a1, a2 = side_corners(U, z)
            els.append(((a1, a2, ("Z", z)), list(zip(SIDE_PARTS, qn))))
    return els

if __name__ == "__main__":
    bnd, _ = boundary_order()
    Q = "/home/user/math-lab/problems/percolation/results/archimedean_bond_2026_12/"
    for pstr, qf in [("0.5044672", "R3lo_cert.q"), ("0.5418416", "R3up_cert.q")]:
        t = time.time()
        p = F(pstr)
        dpP = frontier_dp(lattice_elements(p), bnd)
        lu = [lattice_unit_law(z, p) for z in REGION]
        glP, _ = region_law([(x, l) for x, l, _ in lu], bnd)
        print(pstr, "lattice: DP", len(dpP), "glue", len(glP), "identical:", dpP == glP, "%.1fs" % (time.time() - t))
        q = read_q(Q + qf)
        d = 1
        for x in q: d = d * x.denominator // math.gcd(d, x.denominator)
        qn = [int(x * d) for x in q]
        dpQ = frontier_dp(ref_elements(qn), bnd)
        glQ, _ = region_law(ref_unit_law and [ref_unit_law(z, qn) for z in REGION], bnd)
        print(qf, "reference: DP", len(dpQ), "glue", len(glQ), "identical:", dpQ == glQ, "%.1fs" % (time.time() - t))
