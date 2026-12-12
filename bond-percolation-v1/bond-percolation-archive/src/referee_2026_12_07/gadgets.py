"""Referee re-check (2026-12-07), written from the statement of the draft
paper/bond-488-4612/main.tex only (not from the lab's earlier checkers).

Builds exact gadget laws (Fractions), exact crit values, and job files for
glue.cpp: every gadget is an independent random partition of a few vertices,
given as a list of (labels, probability) with the probability stored as
floor(q * 2^M), M = 126.
"""
from fractions import Fraction as Fr
from itertools import product
import math, json, sys, os

M = 126
ONE = 1 << M


def canon(labels):
    m, out = {}, []
    for l in labels:
        if l not in m:
            m[l] = len(m)
        out.append(m[l])
    return tuple(out)


def bond_law(nverts, edges, terminals):
    """edges: list of (u, v, prob Fraction). Returns {canon labels on terminals: Fraction}."""
    law = {}
    for st in product((0, 1), repeat=len(edges)):
        pr = Fr(1)
        par = list(range(nverts))

        def f(x):
            while par[x] != x:
                par[x] = par[par[x]]
                x = par[x]
            return x
        for s, (u, v, q) in zip(st, edges):
            if s:
                pr *= q
                a, b = f(u), f(v)
                if a != b:
                    par[a] = b
            else:
                pr *= 1 - q
        if pr == 0:
            continue
        key = canon([f(t) for t in terminals])
        law[key] = law.get(key, 0) + pr
    assert sum(law.values()) == 1
    return law


def merge_laws(*laws):
    """law of the join of independent partitions on the same terminal list"""
    first, rest = laws[0], laws[1:]
    cur = dict(first)
    for L in rest:
        new = {}
        for k1, p1 in cur.items():
            for k2, p2 in L.items():
                n = len(k1)
                par = list(range(n))

                def f(x):
                    while par[x] != x:
                        x = par[x]
                    return x
                for k in (k1, k2):
                    rep = {}
                    for i, l in enumerate(k):
                        if l in rep:
                            a, b = f(i), f(rep[l])
                            if a != b:
                                par[a] = b
                        else:
                            rep[l] = i
                key = canon([f(i) for i in range(n)])
                new[key] = new.get(key, 0) + p1 * p2
        cur = new
    return cur


def fix(q):
    return (q.numerator * ONE) // q.denominator


def write_job(path, nverts, boundary, gadgets, meta):
    """gadgets: list of (terminal vertex list, law dict). boundary: cyclic order."""
    with open(path, 'w') as fh:
        fh.write(f"{nverts} {len(boundary)} {len(gadgets)}\n")
        fh.write(' '.join(map(str, boundary)) + '\n')
        for terms, law in gadgets:
            assert sum(law.values()) == 1
            fh.write(f"{len(terms)} {len(law)} " + ' '.join(map(str, terms)) + '\n')
            for k, q in sorted(law.items()):
                assert len(k) == len(terms)
                fh.write(' '.join(map(str, k)) + f" {fix(q):x}\n")
    with open(path + '.meta.json', 'w') as fh:
        json.dump(meta, fh, indent=1)


# ---------------------------------------------------------------- (4,8^2)
# unit vertices: 0=E 1=N 2=W 3=S 4=W' (far end of E-bridge) 5=S' (far end of N-bridge); 6=c (star centre)
def unit488_lattice(p):
    E, N, W, S, Wp, Sp = range(6)
    edges = [(E, N, p), (N, W, p), (W, S, p), (S, E, p), (E, Wp, p), (N, Sp, p)]
    return bond_law(6, edges, [W, S, Wp, Sp])


def unit488_ref(r1, r2, b, y):
    E, N, W, S, Wp, Sp, c = range(7)
    edges = [(c, E, r1), (c, N, r1), (c, W, r2), (c, S, r2), (E, N, y), (E, Wp, b), (N, Sp, b)]
    return bond_law(7, edges, [W, S, Wp, Sp])


def crit488(r1, r2, b, y):
    # generator with apex v: c, E, N, W'(of v+e1), c1, S'(of v+e2), c2
    c, E, N, W1, c1, S2, c2 = range(7)
    edges = [(c, E, r1), (c, N, r1), (E, N, y), (E, W1, b), (W1, c1, r2), (N, S2, b), (S2, c2, r2)]
    law = bond_law(7, edges, [c, c1, c2])
    return law.get((0, 0, 0), 0) - law.get((0, 1, 2), 0), law


def crit488_formula(r1, r2, b, y):
    return (2 * b * r1 * r2 - 1) + y * b * r2 * (1 - r1) * (b * r2 * (1 - r1) + 2 * r1)


def region488(k, l, unitlaw):
    """k units wide, l tall. vertex ids: h(i,j) i=0..k, j=0..l-1 ; v(i,j) i=0..k-1, j=0..l."""
    hid = lambda i, j: i * l + j
    nh = (k + 1) * l
    vid = lambda i, j: nh + i * (l + 1) + j
    nv = nh + k * (l + 1)
    gadgets = []
    for i in range(k):          # column-major, bottom-up
        for j in range(l):
            gadgets.append(([hid(i, j), vid(i, j), hid(i + 1, j), vid(i, j + 1)], unitlaw))
    # boundary, counter-clockwise from bottom-left
    bd = [vid(i, 0) for i in range(k)] + [hid(k, j) for j in range(l)] + \
         [vid(i, l) for i in reversed(range(k))] + [hid(0, j) for j in reversed(range(l))]
    assert len(bd) == 2 * (k + l)
    return nv, bd, gadgets


# ---------------------------------------------------------------- (4,6,12)
R3 = math.sqrt(3)
A1 = (R3, 0.0)
A2 = (R3 / 2, 1.5)


def Apos(m, n):
    return (m * A1[0] + n * A2[0], m * A1[1] + n * A2[1])


def Bpos(m, n):
    x, y = Apos(m, n)
    return (x, y + 1.0)


def A_nbrs(m, n):
    """B-neighbours of A(m,n): directions 90, 210, 330 degrees"""
    return [(m, n), (m, n - 1), (m + 1, n - 1)]


def B_nbrs(m, n):
    return [(m, n), (m, n + 1), (m - 1, n + 1)]


def unitvec(p, q):
    dx, dy = q[0] - p[0], q[1] - p[1]
    d = math.hypot(dx, dy)
    assert abs(d - 1) < 1e-9
    return (dx, dy)


class Geo4612:
    """vertex registry and geometry of the blown-up honeycomb"""

    def __init__(self):
        self.ids, self.pos = {}, []

    def vid(self, key, xy):
        if key not in self.ids:
            self.ids[key] = len(self.pos)
            self.pos.append(xy)
        else:
            q = self.pos[self.ids[key]]
            assert abs(q[0] - xy[0]) < 1e-9 and abs(q[1] - xy[1]) < 1e-9
        return self.ids[key]

    def hexA(self, a, beta, s):  # vertex of A-hexagon of a, facing beta, side s
        pa, pb = Apos(*a), Bpos(*beta)
        u = unitvec(pa, pb)
        nn = (-u[1], u[0])
        return self.vid(('A', a, beta, s), (pa[0] + 0.26 * u[0] + 0.15 * s * nn[0], pa[1] + 0.26 * u[1] + 0.15 * s * nn[1]))

    def hexB(self, beta, a, s):  # vertex of B-hexagon of beta facing a, side s (same s as the bridge)
        pa, pb = Apos(*a), Bpos(*beta)
        u = unitvec(pa, pb)
        nn = (-u[1], u[0])
        return self.vid(('B', beta, a, s), (pb[0] - 0.26 * u[0] + 0.15 * s * nn[0], pb[1] - 0.26 * u[1] + 0.15 * s * nn[1]))

    def centre(self, beta):
        return self.vid(('C', beta), Bpos(*beta))


def hex_sides(geo, verts, centre):
    """verts: list of (vertex id, neighbour key). Returns [(u,v,kind)] kind 'sq' or 'conn'."""
    ang = sorted(verts, key=lambda t: math.atan2(geo.pos[t[0]][1] - centre[1], geo.pos[t[0]][0] - centre[0]))
    out = []
    for i in range(6):
        (u, ku), (v, kv) = ang[i], ang[(i + 1) % 6]
        out.append((u, v, 'sq' if ku == kv else 'conn'))
    assert sum(k == 'sq' for _, _, k in out) == 3
    return out


def A_unit_graph(geo, a, psq, pconn, pbr):
    """returns (local vertex count, local edges, local tip list, global tip ids, tip relative coords)"""
    hv, tips, edges = [], [], []
    for beta in A_nbrs(*a):
        for s in (1, -1):
            hv.append((geo.hexA(a, beta, s), beta))
            tips.append(geo.hexB(beta, a, s))
            edges.append((hv[-1][0], tips[-1], pbr))
    for u, v, kind in hex_sides(geo, hv, Apos(*a)):
        edges.append((u, v, psq if kind == 'sq' else pconn))
    loc = {g: i for i, g in enumerate(sorted({x for e in edges for x in e[:2]}))}
    ledges = [(loc[u], loc[v], q) for u, v, q in edges]
    return len(loc), ledges, [loc[t] for t in tips], tips


def A_unit_law(geo, a, psq, pconn, pbr):
    n, le, lt, tips = A_unit_graph(geo, a, psq, pconn, pbr)
    return tips, bond_law(n, le, lt)


def B_unit_law(geo, beta, p):
    hv = []
    for a in B_nbrs(*beta):
        for s in (1, -1):
            hv.append((geo.hexB(beta, a, s), a))
    sides = hex_sides(geo, hv, Bpos(*beta))
    verts = [v for v, _ in hv]
    loc = {g: i for i, g in enumerate(verts)}
    return verts, bond_law(6, [(loc[u], loc[v], p) for u, v, _ in sides], list(range(6)))


def core_free_law(geo, a, parts, probs, tips_xy):
    """place the archive's core law: tip index i of the archive sits at a + tips_xy[i]"""
    pa = Apos(*a)
    cand = [geo.hexB(b, a, s) for b in A_nbrs(*a) for s in (1, -1)]
    tips = []
    for (x, y) in tips_xy:
        best = min(cand, key=lambda v: (geo.pos[v][0] - pa[0] - x) ** 2 + (geo.pos[v][1] - pa[1] - y) ** 2)
        d = math.hypot(geo.pos[best][0] - pa[0] - x, geo.pos[best][1] - pa[1] - y)
        assert d < 1e-2, d
        tips.append(best)
    assert len(set(tips)) == 6
    law = {}
    for k, q in zip(parts, probs):
        if q:
            ck = canon(k)
            law[ck] = law.get(ck, 0) + q
    return tips, law


def piece_tips(geo, beta, a, orient):
    """u1,u2 = B-hexagon vertices of beta facing a. orient 'A': u1 = the one from which
    the short counter-clockwise turn about C_beta reaches the other; 'B': swapped."""
    t = [geo.hexB(beta, a, s) for s in (1, -1)]
    c = Bpos(*beta)
    ang = [math.atan2(geo.pos[v][1] - c[1], geo.pos[v][0] - c[0]) for v in t]
    d = (ang[1] - ang[0]) % (2 * math.pi)   # ccw turn from t0 to t1
    u1, u2 = (t[0], t[1]) if d < math.pi else (t[1], t[0])
    if orient == 'B':
        u1, u2 = u2, u1
    return u1, u2


def piece_law(al, be, g1, g2):
    ep = 1 - al - be - g1 - g2
    # terminals (u1, u2, C)
    law = {(0, 0, 0): al, (0, 0, 1): be, (0, 1, 0): g1, (0, 1, 1): g2, (0, 1, 2): ep}
    return {k: v for k, v in law.items() if v}


F_A = [(0, 0), (0, 1), (1, 0)]
F_B = [(0, 0), (1, 0), (1, -1)]
F_ORDER = [('A', (0, 0)), ('B', (0, 0)), ('A', (0, 1)), ('B', (1, 0)), ('A', (1, 0)), ('B', (1, -1))]
F_CENTRE = (R3 / 2, 0.5)


def regionF(geo, lattice, p=None, core=None, piece=None, orient='A'):
    """lattice=True: bond model at p. Else reference: core(a)->(tips, law) and piece law tuple."""
    gadgets = []
    for kind, s in F_ORDER:
        if kind == 'A':
            if lattice:
                tips, law = A_unit_law(geo, s, p, p, p)
            else:
                tips, law = core(s)
            gadgets.append((tips, law))
        else:
            if lattice:
                verts, law = B_unit_law(geo, s, p)
                gadgets.append((verts, law))
            else:
                C = geo.centre(s)
                prevA = F_ORDER[F_ORDER.index((kind, s)) - 1][1]
                nbrs = sorted(B_nbrs(*s), key=lambda a: (a != prevA, a in F_A))   # previous A, outside A, next A
                for a in nbrs:
                    u1, u2 = piece_tips(geo, s, a, orient)
                    gadgets.append(([u1, u2, C], piece_law(*piece)))
    # boundary: B-hex vertices of F's B facing outside A, and tips of F's A into outside B
    bd = []
    for b in F_B:
        for a in B_nbrs(*b):
            if a not in F_A:
                bd += [geo.hexB(b, a, 1), geo.hexB(b, a, -1)]
    for a in F_A:
        for b in A_nbrs(*a):
            if b not in F_B:
                bd += [geo.hexB(b, a, 1), geo.hexB(b, a, -1)]
    c = F_CENTRE
    bd.sort(key=lambda v: math.atan2(geo.pos[v][1] - c[1], geo.pos[v][0] - c[0]))
    assert len(set(bd)) == 12
    return bd, gadgets


def crit4612(geo, core_tips, core_law, piece, orient='A', a=(0, 0)):
    """generator of a: its core + its three pieces; terminals the three B-centres."""
    nb = A_nbrs(*a)
    verts = list(core_tips) + [geo.centre(b) for b in nb]
    idx = {v: i for i, v in enumerate(verts)}
    laws = []
    # core lifted to all 9 vertices
    lift = {}
    for k, q in core_law.items():
        lift[canon(list(k) + [100, 101, 102])] = q
    laws.append(lift)
    for j, b in enumerate(nb):
        u1, u2 = piece_tips(geo, b, a, orient)
        pl = piece_law(*piece)
        L = {}
        for k, q in pl.items():
            lab = [1000 + i for i in range(9)]
            lab[idx[u1]], lab[idx[u2]], lab[idx[geo.centre(b)]] = k
            L[canon(lab)] = L.get(canon(lab), 0) + q
        laws.append(L)
    joint = merge_laws(*laws)
    mu = {}
    for k, q in joint.items():
        key = canon(k[6:9])
        mu[key] = mu.get(key, 0) + q
    return mu.get((0, 0, 0), 0) - mu.get((0, 1, 2), 0), mu
