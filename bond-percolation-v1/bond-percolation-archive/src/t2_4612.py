#!/usr/bin/env python3
"""(4,6,12) bond percolation against the RESCALED triangular hyperlattice T^(2) (Argon's "1C").
Spec and proofs: notes/entry-draft-4612-T2.md.  Machinery: kagome_regions (frontier DP, tile
gluing, NC(n) poset, exact flow certificates), archimedean_regions (geometry of (4,6,12)),
law4612 (piece laws).

Coordinates.  B(i,j) are the vertices of the triangular lattice T used in Entries 7/12; the A-site
A(i,j+1) is the up-triangle {x, x+e1, x+e2} of T with base x = (i,j).  T^(2) has vertex set
{B(X) : X in 2Z^2} and hyperedges ("generators") {B(X), B(X+2e1), B(X+2e2)}.  Super-cell X:
  ring   R_X = A(base X), A(base X+e1), A(base X+e2), B(X+e1), B(X+e2), B(X+e1+e2)
               (the 6 honeycomb sites around one honeycomb face = one dodecagon of (4,6,12));
  term   T_X = B(X)            (contracted to a centre C_X with 3 pieces, as in Entry 12);
  hole   H_X = A(base X+e1+e2) (its 3 A-connector edges are DELETED in the reference; its three
               squares are kept, each owned by the generator of the ring B it touches).
Lattice units: A-unit = A-hexagon + its 6 bridges, B-unit = B-hexagon (as in law4612.py).

Reference classes (one parameter each):
  0 ring A-hexagon square sides   1 ring A-hexagon connectors
  2 ring bridges (ring A - ring B) 3 bridges ring A - terminal B
  4 ring B-hexagon square sides   5 ring B-hexagon connectors
  6 hole bridges                  7 hole A-hexagon square sides
and the piece law (alpha, beta, gamma1, gamma2) on {u1, u2, C} at each terminal square side
(law4612.PIECE_LINKS convention).  Full vector: 8 bond parameters + 4 piece parameters.
"""
from __future__ import annotations

import argparse
import itertools
import math
import os
import random
import sys
import time
from fractions import Fraction

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import kagome_regions as kr  # noqa: E402
import archimedean_regions as ar  # noqa: E402
from law4612 import PIECE_LINKS, A_SQUARE_SIDES  # noqa: E402

NB = 8                     # bond classes
NP = 12                    # full parameter vector length


# =================================================================== sites
def Bs(x):
    return ("B", x[0], x[1])


def As(x):
    """A-site whose T-up-triangle has base x."""
    return ("A", x[0], x[1] + 1)


def base_of(A):
    return (A[1], A[2] - 1)


def add(x, *ys):
    return (x[0] + sum(y[0] for y in ys), x[1] + sum(y[1] for y in ys))


E1, E2, E12 = (1, 0), (0, 1), (1, 1)


def supercell(X):
    return {"ringA": [As(X), As(add(X, E1)), As(add(X, E2))],
            "ringB": [Bs(add(X, E1)), Bs(add(X, E2)), Bs(add(X, E12))],
            "term": Bs(X), "hole": As(add(X, E12))}


def classify(site):
    """(kind, X) with kind in ringA / ringB / term / hole."""
    if site[0] == "B":
        x = (site[1], site[2])
        par = (x[0] % 2, x[1] % 2)
        if par == (0, 0):
            return "term", x
        return "ringB", (x[0] - par[0], x[1] - par[1])
    x = base_of(site)
    par = (x[0] % 2, x[1] % 2)
    if par == (1, 1):
        return "hole", (x[0] - 1, x[1] - 1)
    return "ringA", (x[0] - par[0], x[1] - par[1])


def a_nbrs(A):
    return ar.a_nbrs(A[1], A[2])


def b_nbrs(B):
    i, j = B[1], B[2]
    return [(270, ("A", i, j)), (30, ("A", i, j + 1)), (150, ("A", i - 1, j + 1))]


def theta_AB(A, B):
    for th, b in a_nbrs(A):
        if b == B:
            return th
    raise KeyError((A, B))


def a_square_side(A, B):
    """A-hexagon edge facing B (vertex pair)."""
    th = theta_AB(A, B)
    a, b = A_SQUARE_SIDES[{90: 0, 210: 1, 330: 2}[th]]
    return (ar.h_vert(A, a), ar.h_vert(A, b))


def b_square_side(B, A):
    """B-hexagon edge facing A, as (u1, u2) = (corner a, corner b) of ar.B_SQUARE_SIDES."""
    th = (theta_AB(A, B) + 180) % 360
    a, b = ar.B_SQUARE_SIDES[{270: 0, 30: 1, 150: 2}[th]]
    return (ar.h_vert(B, a), ar.h_vert(B, b))


def bridges(A, B):
    return ar.double_bridge(A, B, theta_AB(A, B))


# =================================================================== reference cells
def ekey(e):
    return frozenset(e)


def _a_unit_edges(A):
    E = list(ar.hexagon(A))
    for th, B in a_nbrs(A):
        E.extend(ar.double_bridge(A, B, th))
    return E


def reference_cells_of(site):
    """Reference objects carried by the lattice unit of `site`.  Returns a list of
    (kind, payload, owner X, cls) with kind 'bond' (payload = edge), 'piece' (payload =
    (u1, u2, C)), or 'deleted' (payload = edge)."""
    kind, X = classify(site)
    out = []
    if kind == "ringA":
        A = site
        sq = {ekey(a_square_side(A, B)) for _, B in a_nbrs(A)}
        for e in ar.hexagon(A):
            out.append(("bond", e, X, 0 if ekey(e) in sq else 1))
        for _, B in a_nbrs(A):
            kb, XB = classify(B)
            for e in bridges(A, B):
                if kb == "term":
                    out.append(("bond", e, X, 3))
                else:
                    assert kb == "ringB" and XB == X, (A, B, kb, XB, X)
                    out.append(("bond", e, X, 2))
    elif kind == "ringB":
        B = site
        sq = {ekey(b_square_side(B, A)) for _, A in b_nbrs(B)}
        for e in ar.hexagon(B):
            out.append(("bond", e, X, 4 if ekey(e) in sq else 5))
    elif kind == "hole":
        A = site
        sq = {}
        for _, B in a_nbrs(A):
            kb, XB = classify(B)
            assert kb == "ringB"
            sq[ekey(a_square_side(A, B))] = XB
            for e in bridges(A, B):
                out.append(("bond", e, XB, 6))
        for e in ar.hexagon(A):
            if ekey(e) in sq:
                out.append(("bond", e, sq[ekey(e)], 7))
            else:
                out.append(("deleted", e, None, None))
    else:   # terminal
        B = site
        C = ("C", B[1], B[2])
        sq = {}
        for _, A in b_nbrs(B):
            ka, XA = classify(A)
            assert ka == "ringA"
            u1, u2 = b_square_side(B, A)
            sq[ekey((u1, u2))] = XA
            out.append(("piece", (u1, u2, C), XA, None))
        for e in ar.hexagon(B):
            if ekey(e) not in sq:
                out.append(("deleted", e, None, None))
    return out


def region_of(site):
    kind, X = classify(site)
    return ("R", X) if kind in ("ringA", "ringB") else (kind[0].upper(), X)


# =================================================================== geometry checks
def geometry_checks(log, R=4):
    """Window checks of the decomposition (all [verified] statements of entry draft section 1)."""
    t0 = time.time()
    sites = [(t, i, j) for t in "AB" for i in range(-3 * R, 3 * R + 1)
             for j in range(-3 * R, 3 * R + 1)]
    inner = [s for s in sites if abs(s[1]) <= R and abs(s[2]) <= R]
    # (a) lattice units partition the edges; every lattice edge is in exactly one unit
    unit_of_edge = {}
    for s in sites:
        for e in (_a_unit_edges(s) if s[0] == "A" else ar.hexagon(s)):
            k = ekey(e)
            assert k not in unit_of_edge, "edge in two units"
            unit_of_edge[k] = s
    # every vertex of an inner unit has degree 3 and all 3 edges are known
    adj = {}
    for k in unit_of_edge:
        for v in k:
            adj.setdefault(v, set()).add(k)
    for s in inner:
        for e in (_a_unit_edges(s) if s[0] == "A" else ar.hexagon(s)):
            for v in e:
                assert len(adj[v]) == 3, "vertex degree != 3"
    # (b) reference cells: each lattice edge of an inner unit is a bond / piece side / deleted
    #     exactly once; each cell has one owner (generator) and one region
    owners_of_vertex, regions_of_vertex_ref = {}, {}
    gen_terms = {}
    ndel = nbond = npiece = 0
    for s in sites:
        reg = region_of(s)
        for kind, pay, X, c in reference_cells_of(s):
            if kind == "deleted":
                ndel += s in inner
                continue
            verts = pay if kind == "bond" else pay
            for v in verts:
                owners_of_vertex.setdefault(v, set()).add(X)
                regions_of_vertex_ref.setdefault(v, set()).add(reg)
            if kind == "piece":
                npiece += s in inner
                gen_terms.setdefault(X, set()).add(pay[2])
            else:
                nbond += s in inner
    # (c) only the centres C are shared between generators; each C has 3 owners
    nC = 0
    for v, ow in owners_of_vertex.items():
        if v[0] == "C":
            if abs(v[1]) <= R and abs(v[2]) <= R:
                assert len(ow) == 3, ("centre with != 3 generators", v, ow)
                nC += 1
        else:
            assert len(ow) == 1, ("vertex shared by two generators", v, ow)
    # (d) T^(2) incidence: generator X has terminals C(X), C(X+2e1), C(X+2e2)
    ngen = 0
    for X, ts in gen_terms.items():
        if abs(X[0]) <= R and abs(X[1]) <= R:
            want = {("C",) + X, ("C",) + add(X, (2, 0)), ("C",) + add(X, (0, 2))}
            assert ts == want, (X, ts)
            ngen += 1
    # (e) region boundaries: lattice vs reference
    regions_of_vertex_lat = {}
    for s in sites:
        reg = region_of(s)
        for e in (_a_unit_edges(s) if s[0] == "A" else ar.hexagon(s)):
            for v in e:
                regions_of_vertex_lat.setdefault(v, set()).add(reg)
    nreg = 0
    for s in inner:
        reg = region_of(s)
        lat_b = {v for v, rs in regions_of_vertex_lat.items() if reg in rs and len(rs) > 1}
        ref_b = {v for v, rs in regions_of_vertex_ref.items() if reg in rs and len(rs) > 1}
        assert lat_b == ref_b, ("boundary mismatch", reg)
        nreg += 1
    ncells = len([s for s in inner])
    log("  [geom] window |i|,|j| <= %d: every edge in exactly one lattice unit; per inner unit "
        "the reference has %d bonds, %d pieces, %d deleted edges (%d units); only centres C are "
        "shared between generators, each by exactly 3 (%d centres); generator X has terminals "
        "C(X), C(X+2e1), C(X+2e2) (%d generators) => T^(2) = T up to X -> X/2; lattice and "
        "reference region boundaries coincide (%d unit checks)  (%.1fs)"
        % (R, nbond, npiece, ndel, ncells, nC, ngen, nreg, time.time() - t0))
    # density check: per super-cell 72 lattice edges, 6 deleted, 3 pieces (each replacing 1 edge)
    return True


# =================================================================== generator law
class GenT2:
    """Partition law of the 6 terminal-side corners (u1,u2 at C(X), C(X+2e1), C(X+2e2)) of
    generator X = 0 induced by its bonds (ring + hole squares), then crit = mu_ABC - mu_empty
    after adding the three pieces."""

    def __init__(self, X=(0, 0)):
        sc = supercell(X)
        rA, rB = sc["ringA"], sc["ringB"]
        order = [rA[0], rB[0], rA[1], rB[2], rA[2], rB[1]]     # cyclic around the face
        units, self.edges, self.classes = [], [], []
        terms = [sc["term"], Bs(add(X, (2, 0))), Bs(add(X, (0, 2)))]
        self.pairs = []
        for t in terms:
            for _, A in b_nbrs(t):
                if A in rA:
                    self.pairs.append(b_square_side(t, A))
        assert len(self.pairs) == 3
        self.u = [v for pr in self.pairs for v in pr]
        for s in order:
            E, C = [], []
            for kind, pay, owner, c in reference_cells_of(s):
                assert owner == X and kind == "bond"
                E.append(pay)
                C.append(c)
            if s[0] == "B":       # add the hole square of this ring B
                for _, A in b_nbrs(s):
                    if classify(A)[0] == "hole":
                        for kind, pay, owner, c in reference_cells_of(A):
                            if kind == "bond" and owner == X:
                                E.append(pay)
                                C.append(c)
            units.append((s, E, C))
            self.edges += E
            self.classes += C
        assert len(self.edges) == 63
        cnt = {}
        for s, E, C in units:
            vs = {v for e in E for v in e}
            for v in vs:
                cnt[v] = cnt.get(v, 0) + 1
        self.tabs, tips_all = [], []
        for s, E, C in units:
            vs = []
            for e in E:
                for v in e:
                    if v not in vs:
                        vs.append(v)
            tips = [v for v in vs if cnt[v] == 2 or v in self.u]
            sizes = [C.count(c) for c in range(NB)]
            self.tabs.append(kr.TileTable(kr.frontier_dp(E, C, tips, sizes), sizes))
            tips_all.append(tips)
        self.stages, final = kr.glue([t.parts for t in self.tabs], tips_all, self.u)
        self.final = final
        self.combos = list(itertools.product(range(5), repeat=3))
        self.cidx = np.array(self.combos, dtype=np.int64)
        sgn = np.zeros((len(final), len(self.combos)), dtype=np.int64)
        for pi, part in enumerate(final):
            for ci, combo in enumerate(self.combos):
                par = list(range(9))

                def fd(x):
                    while par[x] != x:
                        x = par[x]
                    return x

                def un(a, b):
                    ra, rb = fd(a), fd(b)
                    if ra != rb:
                        par[rb] = ra
                for i in range(6):
                    for j in range(i):
                        if part[i] == part[j]:
                            un(i, j)
                for g, o in enumerate(combo):
                    loc = (2 * g, 2 * g + 1, 6 + g)
                    for a, b in PIECE_LINKS[o]:
                        un(loc[a], loc[b])
                t = [fd(6), fd(7), fd(8)]
                if t[0] == t[1] == t[2]:
                    sgn[pi, ci] = 1
                elif len(set(t)) == 3:
                    sgn[pi, ci] = -1
        self.sgn = sgn

    def ulaw_float(self, theta):
        v = self.tabs[0].eval_float(list(theta[:NB]))
        for j, (A, Tt, O, nout) in enumerate(self.stages):
            v = np.bincount(O, weights=v[A] * self.tabs[j + 1].eval_float(list(theta[:NB]))[Tt],
                            minlength=nout)
        return v

    def ulaw_exact(self, theta):
        vs, den = [], 1
        for t in self.tabs:
            v, d = t.eval_exact(list(theta[:NB]))
            vs.append(v)
            den *= d
        v = vs[0]
        for j, (A, Tt, O, nout) in enumerate(self.stages):
            tv = vs[j + 1]
            new = [0] * nout
            for a, t, o in zip(A.tolist(), Tt.tolist(), O.tolist()):
                new[o] += v[a] * tv[t]
            v = new
        return v, den

    def crit(self, theta):
        pr = piece_probs(theta)
        if all(isinstance(x, float) for x in theta):
            w = self.ulaw_float(theta)
            prn = np.array(pr, dtype=float)
            cw = prn[self.cidx[:, 0]] * prn[self.cidx[:, 1]] * prn[self.cidx[:, 2]]
            return float(w @ (self.sgn @ cw))
        theta = [Fraction(x) for x in theta]
        pr = piece_probs(theta)
        nums, den = self.ulaw_exact(theta)
        assert sum(nums) == den
        cw = [pr[i] * pr[j] * pr[k] for i, j, k in self.combos]
        tot = Fraction(0)
        for pi, nm in enumerate(nums):
            if nm:
                row = self.sgn[pi]
                s = sum(int(row[ci]) * cw[ci] for ci in range(len(cw)) if row[ci])
                tot += Fraction(nm, den) * s
        return tot

    def mu(self, theta):
        """Full corner law (ABC, AB|C, AC|B, BC|A, none) -- float; for the positivity margin."""
        w = self.ulaw_float(theta)
        prn = np.array(piece_probs(theta), dtype=float)
        cw = prn[self.cidx[:, 0]] * prn[self.cidx[:, 1]] * prn[self.cidx[:, 2]]
        out = np.zeros(5)
        for pi, part in enumerate(self.final):
            for ci, combo in enumerate(self.combos):
                if w[pi] * cw[ci] == 0:
                    continue
                par = list(range(9))

                def fd(x):
                    while par[x] != x:
                        x = par[x]
                    return x
                for i in range(6):
                    for j in range(i):
                        if part[i] == part[j]:
                            a, b = fd(i), fd(j)
                            if a != b:
                                par[b] = a
                for g, o in enumerate(combo):
                    loc = (2 * g, 2 * g + 1, 6 + g)
                    for a, b in PIECE_LINKS[o]:
                        x, y = fd(loc[a]), fd(loc[b])
                        if x != y:
                            par[y] = x
                t = (fd(6), fd(7), fd(8))
                k = 0 if t[0] == t[1] == t[2] else 1 if t[0] == t[1] else 2 if t[0] == t[2] \
                    else 3 if t[1] == t[2] else 4
                out[k] += w[pi] * cw[ci]
        return out


def piece_probs(theta):
    a, bt, g1, g2 = theta[8], theta[9], theta[10], theta[11]
    return (a, bt, g1, g2, 1 - a - bt - g1 - g2)


def graph_piece(r, y):
    return (r * r + 2 * r * (1 - r) * y, (1 - r) ** 2 * y, r * (1 - r) * (1 - y),
            r * (1 - r) * (1 - y))


# =================================================================== independent check
def numeric_frontier(edges, probs, boundary):
    """Plain numeric edge-by-edge frontier DP (independent of kr.frontier_dp): dict canonical
    RGS over `boundary` -> probability (works for floats and Fractions)."""
    last = {}
    for i, (u, v) in enumerate(edges):
        last[u] = last[v] = i
    keep = list(boundary)
    pos = {v: i for i, v in enumerate(keep)}
    st0 = tuple(range(len(keep)))
    states = {st0: 1}
    bset = set(boundary)
    for i, ((u, v), p) in enumerate(zip(edges, probs)):
        for w in (u, v):
            if w not in pos:
                pos[w] = len(keep)
                keep.append(w)
                states = {s + (len(set(s)),): x for s, x in states.items()}
        a, b = pos[u], pos[v]
        new = {}
        for s, x in states.items():
            new[s] = new.get(s, 0) + x * (1 - p)
            la, lb = s[a], s[b]
            s2 = kr.canon(tuple(la if z == lb else z for z in s)) if la != lb else s
            new[s2] = new.get(s2, 0) + x * p
        states = new
        for w in {u, v}:
            if last[w] == i and w not in bset:
                k = pos.pop(w)
                keep.pop(k)
                for z in keep[k:]:
                    pos[z] -= 1
                new = {}
                for s, x in states.items():
                    s2 = kr.canon(s[:k] + s[k + 1:])
                    new[s2] = new.get(s2, 0) + x
                states = new
    return states


def crit_direct(gen, theta_bond, r, y):
    """crit by one edge-level DP on the whole generator with GRAPH pieces (arms r, side y)."""
    E = list(gen.edges)
    P = [theta_bond[c] for c in gen.classes]
    Cs = [("C", "t", g) for g in range(3)]
    for g, (u1, u2) in enumerate(gen.pairs):
        E += [(u1, Cs[g]), (u2, Cs[g]), (u1, u2)]
        P += [r, r, y]
    st = numeric_frontier(E, P, Cs)
    return st.get((0, 0, 0), 0) - st.get((0, 1, 2), 0)


def validate(log):
    t0 = time.time()
    geometry_checks(log)
    gen = GenT2()
    log("  [gen] generator: 63 bond edges + 3 pieces; %d realised partitions of the 6 terminal-"
        "side corners (%.1fs)" % (len(gen.final), time.time() - t0))
    rnd = random.Random(5)
    th = [Fraction(rnd.randint(30, 95), 100) for _ in range(NB)]
    r, y = Fraction(rnd.randint(30, 95), 100), Fraction(rnd.randint(5, 95), 100)
    a = gen.crit(th + list(graph_piece(r, y)))                 # exact (Fractions)
    af = gen.crit([float(x) for x in th] + [float(x) for x in graph_piece(r, y)])
    b = crit_direct(gen, [float(x) for x in th], float(r), float(y))   # independent DP, float
    assert abs(af - float(a)) < 1e-12 and abs(b - float(a)) < 1e-12, (a, af, b)
    log("  [gen] crit: unit gluing (exact) == unit gluing (float) == one edge-level numeric DP "
        "on the whole generator with graph pieces (float), at a random rational point: %.15f"
        % float(a))
    # degenerate limits
    one = [Fraction(1)] * NB
    for s in (Fraction(1, 3), Fraction(3, 4)):
        # all bonds open: the 6 corners are one block; pieces join C to it w.p. s = 1 - beta - eps
        lawp = (s, Fraction(0), Fraction(0), Fraction(0))
        c = gen.crit(one + list(lawp))
        assert c == s ** 3 - (1 - s) ** 3 - 3 * s * (1 - s) ** 2
    log("  [gen] all bonds open, piece law (s,0,0,0): crit = s^3 - (1-s)^3 - 3s(1-s)^2 (exact)")
    log("  validation %.1fs" % (time.time() - t0))
    return gen


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--validate", action="store_true")
    ap.add_argument("--scan", action="store_true", help="uniform-parameter threshold scan")
    args = ap.parse_args(argv)

    def log(m):
        print(m, flush=True)
    if args.validate:
        validate(log)
    if args.scan:
        gen = GenT2()
        scan(gen, log)


def root(f, lo=0.3, hi=0.99):
    flo, fhi = f(lo), f(hi)
    if flo * fhi > 0:
        return None
    for _ in range(60):
        m = (lo + hi) / 2
        if (f(m) < 0) == (flo < 0):
            lo = m
        else:
            hi = m
    return (lo + hi) / 2


def scan(gen, log):
    """Thresholds of simple uniform references (float, heuristic orientation only)."""
    def th(q, pieces):
        return [q] * NB + list(pieces)
    rows = [
        ("pieces = graph star (r=q, y=q)", lambda q: th(q, graph_piece(q, q))),
        ("pieces = graph star (r=q, y=0)", lambda q: th(q, graph_piece(q, 0.0))),
        ("pieces = all joined (alpha=1)", lambda q: th(q, (1.0, 0.0, 0.0, 0.0))),
        ("hole squares off (6,7 = 0), star (q,q)",
         lambda q: [q] * 6 + [0.0, 0.0] + list(graph_piece(q, q))),
    ]
    for name, f in rows:
        rt = root(lambda q: gen.crit(f(q)))
        log("  [scan] %-42s q* = %s" % (name, "%.6f" % rt if rt else "none"))


if __name__ == "__main__":
    main()
