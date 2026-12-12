"""Exact unit / region laws for (3,4,6,4) bond region R3 and its reference.

All weights are exact integers with an explicit common denominator.
"""
import math, sys, itertools, pickle
from fractions import Fraction
from collections import defaultdict
from geom import build, U_corners, D_corners, centre, emb, L
from labels import label_all

R = 6
verts, edges, hexof, _ = build(R)
lab = label_all(verts, hexof)
inv = {lab[v]: v for v in lab}
E = {tuple(sorted(e)) for e in edges}
adj = defaultdict(set)
for a, b in E:
    adj[a].add(b); adj[b].add(a)

def U_of_point(z):
    return [(z[0], z[1]), (z[0] - 1, z[1]), (z[0], z[1] - 1)]

def unit_graph(z):
    """edges of unit z from geometry: z's triangle, plus for each U containing z the A-side and rungs."""
    Bv = [v for v in lab if lab[v][0] == ("B", z)]
    assert len(Bv) == 3
    es = set()
    for a in Bv:
        for b in adj[a]:
            lb = lab[b]
            if lb[0] == ("B", z):
                es.add(tuple(sorted((a, b))))
            else:
                assert lb[0][0] == "A" and lb[1] == lab[a][1]   # rung (U,D)-(z,D)
                es.add(tuple(sorted((a, b))))
    # A-sides: between the two A-corners of square (U,z)
    Acs = sorted({v for e in es for v in e if lab[v][0][0] == "A"}, key=lambda v: lab[v])
    for a in Acs:
        for b in Acs:
            if a < b and (a, b) in E and lab[a][0] == lab[b][0]:
                es.add((a, b))
    assert len(es) == 12, len(es)
    return sorted(es), Acs, Bv

# ---------- partitions ----------
def canon(blocks_of):  # list of labels -> restricted growth tuple
    m = {}
    out = []
    for x in blocks_of:
        if x not in m:
            m[x] = len(m)
        out.append(m[x])
    return tuple(out)

def find(par, x):
    while par[x] != x:
        par[x] = par[par[x]]
        x = par[x]
    return x

def unit_lattice_counts(z):
    """returns terminals (A-corner vertex ids, sorted by label) and dict partition -> list c[k] (# configs with k open edges)."""
    es, Acs, Bv = unit_graph(z)
    vs = Acs + Bv
    idx = {v: i for i, v in enumerate(vs)}
    m = len(es)
    out = defaultdict(lambda: [0] * (m + 1))
    for mask in range(1 << m):
        par = list(range(len(vs)))
        k = 0
        for t, (a, b) in enumerate(es):
            if mask >> t & 1:
                k += 1
                ra, rb = find(par, idx[a]), find(par, idx[b])
                if ra != rb:
                    par[ra] = rb
        out[canon([find(par, idx[v]) for v in Acs])][k] += 1
    return Acs, dict(out)

def lattice_unit_law(z, p):
    Acs, cnt = unit_lattice_counts(z)
    a, b = p.numerator, p.denominator
    m = 12
    law = {}
    for part, c in cnt.items():
        law[part] = sum(c[k] * a ** k * (b - a) ** (m - k) for k in range(m + 1))
    assert sum(law.values()) == b ** m
    return Acs, law, b ** m

# side partitions on (a1, a2, Z): sep, aa, 1 (a1Z|a2), 2 (a2Z|a1), all
SIDE_PARTS = [(0, 1, 2), (0, 0, 1), (0, 1, 0), (0, 1, 1), (0, 0, 0)]

def side_corners(U, z):
    """A-corners of square (U,z) as vertex ids, ordered a1<a2 by lex order of D-coordinates."""
    cs = [v for v in lab if lab[v][0] == ("A", U) and z in D_corners(*lab[v][1])]
    assert len(cs) == 2
    cs.sort(key=lambda v: lab[v][1])
    return cs

def ref_unit_law(z, qnum):
    """qnum: 5 integers (common denominator d). terminals = A-corners sorted by label; Z internal."""
    sides = [side_corners(U, z) for U in U_of_point(z)]
    Acs = sorted({v for s in sides for v in s}, key=lambda v: lab[v])
    assert len(Acs) == 6
    vs = Acs + ["Z"]
    idx = {v: i for i, v in enumerate(vs)}
    law = defaultdict(int)
    for choice in itertools.product(range(5), repeat=3):
        w = 1
        par = list(range(len(vs)))
        for s, c in zip(sides, choice):
            w *= qnum[c]
            trip = [idx[s[0]], idx[s[1]], idx["Z"]]
            sp = SIDE_PARTS[c]
            for x in range(3):
                for y in range(x + 1, 3):
                    if sp[x] == sp[y]:
                        ra, rb = find(par, trip[x]), find(par, trip[y])
                        if ra != rb:
                            par[ra] = rb
        if w:
            law[canon([find(par, idx[v]) for v in Acs])] += w
    return Acs, dict(law)

def glue(T1, law1, T2, law2, keep):
    """T1, T2 vertex lists; laws partition->int; result over 'keep' (list), product weights."""
    allv = list(dict.fromkeys(T1 + T2))
    idx = {v: i for i, v in enumerate(allv)}
    i1 = [idx[v] for v in T1]
    i2 = [idx[v] for v in T2]
    ik = [idx[v] for v in keep]
    n = len(allv)
    out = defaultdict(int)
    cache = {}
    for p1, w1 in law1.items():
        for p2, w2 in law2.items():
            key = (p1, p2)
            par = list(range(n))
            # blocks of p1
            first = {}
            for t, bl in zip(i1, p1):
                if bl in first:
                    ra, rb = find(par, t), find(par, first[bl])
                    if ra != rb: par[ra] = rb
                else:
                    first[bl] = t
            first = {}
            for t, bl in zip(i2, p2):
                if bl in first:
                    ra, rb = find(par, t), find(par, first[bl])
                    if ra != rb: par[ra] = rb
                else:
                    first[bl] = t
            out[canon([find(par, t) for t in ik])] += w1 * w2
    return dict(out)

REGION = [(0, 0), (1, 0), (0, 1)]

def boundary_order():
    """12 boundary A-corners of R3, in cyclic (angular) order around the region centroid."""
    cnt = defaultdict(int)
    for z in REGION:
        _, Acs, _ = unit_graph(z)
        for v in Acs:
            cnt[v] += 1
    bnd = [v for v in cnt if cnt[v] == 1]
    internal = [v for v in cnt if cnt[v] == 2]
    cx = sum(verts[v][0] for v in cnt) / len(cnt)
    cy = sum(verts[v][1] for v in cnt) / len(cnt)
    bnd.sort(key=lambda v: math.atan2(verts[v][1] - cy, verts[v][0] - cx))
    return bnd, internal

def region_law(unit_laws, bnd):
    """unit_laws: list of (Acs, law) for the 3 units; glue sequentially, keep only still-needed vertices."""
    (T1, l1), (T2, l2), (T3, l3) = unit_laws
    keep12 = [v for v in dict.fromkeys(T1 + T2) if v in bnd or v in T3]
    l12 = glue(T1, l1, T2, l2, keep12)
    return glue(keep12, l12, T3, l3, bnd), len(l12)

def is_nc(part):
    n = len(part)
    for a, b, c, d in itertools.combinations(range(n), 4):
        if part[a] == part[c] and part[b] == part[d] and part[a] != part[b]:
            return False
    return True

def gen_crit(qnum):
    """generator on U(0,0): its 3 sides glued at its A-corners; terminals Z_z for z in U."""
    U = (0, 0)
    sides = [(z, side_corners(U, z)) for z in U_corners(*U)]
    Ac = sorted({v for _, s in sides for v in s})
    assert len(Ac) == 3
    vs = Ac + [("Z", z) for z, _ in sides]
    idx = {v: i for i, v in enumerate(vs)}
    pall = psep = 0
    law = defaultdict(int)
    for choice in itertools.product(range(5), repeat=3):
        w = 1
        par = list(range(len(vs)))
        for (z, s), c in zip(sides, choice):
            w *= qnum[c]
            trip = [idx[s[0]], idx[s[1]], idx[("Z", z)]]
            sp = SIDE_PARTS[c]
            for x in range(3):
                for y in range(x + 1, 3):
                    if sp[x] == sp[y]:
                        ra, rb = find(par, trip[x]), find(par, trip[y])
                        if ra != rb: par[ra] = rb
        pt = canon([find(par, idx[("Z", z)]) for z, _ in sides])
        law[pt] += w
    return dict(law)

def read_q(path):
    vals = []
    for line in open(path):
        line = line.strip()
        if line and not line.startswith("#"):
            vals.append(Fraction(line))
    assert len(vals) == 5
    return vals
