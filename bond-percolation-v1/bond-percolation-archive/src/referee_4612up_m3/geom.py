#!/usr/bin/env python3
"""Referee geometry for (4,6,12) region F and its B-centred T-hyperlattice reference (machine 3).

Written from the definitions (notes/entry-draft-4612-upper.md Sec. 1, entry-draft-4612-T2.md Sec. 4),
imports no lab module.  Unit edge length; vertices are identified by rounded coordinates.

  honeycomb bond length L = 1 + sqrt 3; A(i,j) = L*(sqrt3*i + sqrt3/2*j, 3/2*j), B(i,j) = A(i,j) + (0,L)
  every honeycomb site s carries a regular hexagon of circumradius 1, corners at angles 60k deg
  bridges = the two unit edges joining the facing corners of adjacent hexagons
  A-unit = A-hexagon + its 6 bridges; B-unit = B-hexagon.  Units partition the edges.
  region F(z) = the 3 A-units and 3 B-units around a colour-0 honeycomb face z (a dodecagon)
  reference: core(a) = random partition of the 6 far ends ("tips") of a's bridges;
             piece(a,b) = random partition of (u1, u2, c_b), u1,u2 the corners of b facing a,
             u1 -> u2 counter-clockwise about b; the 3 connector edges of b are deleted.
"""
from __future__ import annotations

import itertools
import math

SQ3 = math.sqrt(3.0)
L = 1.0 + SQ3
V1 = (L * SQ3, 0.0)
V2 = (L * SQ3 / 2, L * 1.5)


def key(x, y):
    return (round(x * 1e6), round(y * 1e6))


def site_xy(t, i, j):
    x, y = V1[0] * i + V2[0] * j, V1[1] * i + V2[1] * j
    return (x, y + L) if t == "B" else (x, y)


def corner(site, k):
    x, y = site_xy(*site)
    a = math.pi * k / 3
    return key(x + math.cos(a), y + math.sin(a))


def corner_xy(site, k):
    x, y = site_xy(*site)
    a = math.pi * k / 3
    return (x + math.cos(a), y + math.sin(a))


def nbrs(site):
    """Honeycomb neighbours, found by distance (not by a formula)."""
    t, i, j = site
    x, y = site_xy(*site)
    other = "B" if t == "A" else "A"
    out = []
    for di in range(-2, 3):
        for dj in range(-2, 3):
            s = (other, i + di, j + dj)
            u, v = site_xy(*s)
            if abs(math.hypot(u - x, v - y) - L) < 1e-9:
                ang = round(math.degrees(math.atan2(v - y, u - x))) % 360
                out.append((ang, s))
    assert len(out) == 3, (site, out)
    return sorted(out)


def bridges(a, b):
    """The two unit edges between corners of adjacent hexagons a, b (by distance)."""
    out = []
    for k in range(6):
        for m in range(6):
            p, q = corner_xy(a, k), corner_xy(b, m)
            if abs(math.hypot(p[0] - q[0], p[1] - q[1]) - 1.0) < 1e-9:
                out.append((corner(a, k), corner(b, m)))
    assert len(out) == 2, (a, b, out)
    return out


def hexagon(site):
    return [(corner(site, k), corner(site, k + 1)) for k in range(6)]


def a_unit(a):
    E = list(hexagon(a))
    for _, b in nbrs(a):
        E += bridges(a, b)
    return E


def b_unit(b):
    return hexagon(b)


def tips(a):
    """[(direction of b from a, b, (tip1, tip2))]; the tips are corners of b."""
    out = []
    for ang, b in nbrs(a):
        br = bridges(a, b)
        out.append((ang, b, tuple(e[1] for e in br)))
    return out


def piece_vertices(a, b):
    """(u1, u2, centre) of piece(a,b): u1 -> u2 is counter-clockwise about b."""
    x, y = site_xy(*b)
    xa, ya = site_xy(*a)
    phi = math.degrees(math.atan2(ya - y, xa - x))
    k1 = round((phi - 30) / 60) % 6
    k2 = (k1 + 1) % 6
    u1, u2 = corner(b, k1), corner(b, k2)
    # sanity: these are exactly the far ends of a's bridges to b
    assert {u1, u2} == {e[1] for e in bridges(a, b)}
    return (u1, u2, ("c",) + b)


# --------------------------------------------------------------------------- faces / regions
def face_sites(z):
    """The 6 honeycomb sites at distance L from the point z (a honeycomb face centre)."""
    out = []
    for t in "AB":
        for i in range(-12, 13):
            for j in range(-12, 13):
                x, y = site_xy(t, i, j)
                if abs(math.hypot(x - z[0], y - z[1]) - L) < 1e-9:
                    out.append(((t, i, j), math.degrees(math.atan2(y - z[1], x - z[0])) % 360))
    assert len(out) == 6, (z, out)
    out.sort(key=lambda s: s[1])
    return [s for s, _ in out]


Z0 = (L * math.cos(math.radians(30)), L * math.sin(math.radians(30)))   # a face of A(0,0)
U1 = (V1[0] + V2[0], V1[1] + V2[1])                 # colour-0 face sublattice (index 3)
U2 = (2 * V2[0] - V1[0], 2 * V2[1] - V1[1])


def face(m, n):
    return (Z0[0] + m * U1[0] + n * U2[0], Z0[1] + m * U1[1] + n * U2[1])


class Region:
    def __init__(self, z):
        self.z = z
        self.sites = face_sites(z)
        self.A = [s for s in self.sites if s[0] == "A"]
        self.B = [s for s in self.sites if s[0] == "B"]
        assert len(self.A) == 3 and len(self.B) == 3
        # lattice
        self.units = [("A", a, a_unit(a)) for a in self.A] + [("B", b, b_unit(b)) for b in self.B]
        self.edges = [e for _, _, E in self.units for e in E]
        # reference cells
        self.cores = []
        for a in self.A:
            tp = tips(a)
            self.cores.append((a, [v for _, _, pr in tp for v in pr]))
        self.pieces = []
        for b in self.B:
            for _, a in nbrs(b):
                self.pieces.append((a, b, piece_vertices(a, b)))

    def lattice_vertices(self):
        return {v for e in self.edges for v in e}

    def ref_vertices(self):
        s = set()
        for _, vs in self.cores:
            s |= set(vs)
        for _, _, vs in self.pieces:
            s |= set(vs)
        return s


def check_tiling(R=3):
    """Translates of F tile units; every unit in a central window lies in exactly one translate;
    lattice and reference boundaries of F(0,0) coincide.  Returns (F, boundary in cyclic order)."""
    regs = {(m, n): Region(face(m, n)) for m in range(-R, R + 1) for n in range(-R, R + 1)}
    owner = {}
    for mn, r in regs.items():
        for s in r.sites:
            assert s not in owner, ("site in two regions", s)
            owner[s] = mn
    # every site near the centre is owned
    for t in "AB":
        for i in range(-3, 4):
            for j in range(-3, 4):
                assert (t, i, j) in owner, ("site not covered", (t, i, j))
    # edges disjoint across translates
    eown = {}
    for mn, r in regs.items():
        for e in r.edges:
            k = frozenset(e)
            assert k not in eown, ("edge in two regions", e)
            eown[k] = mn
    F = regs[(0, 0)]
    assert len(F.edges) == 54 and len(set(frozenset(e) for e in F.edges)) == 54
    # boundary: vertices of F lying in another translate
    others_lat, others_ref = set(), set()
    for mn, r in regs.items():
        if mn != (0, 0):
            others_lat |= r.lattice_vertices()
            others_ref |= r.ref_vertices()
    bl = F.lattice_vertices() & others_lat
    br = F.ref_vertices() & others_ref
    assert bl == br, "lattice and reference boundaries differ"
    assert len(bl) == 12
    # every reference cell of F is owned by exactly one region and the centres are not shared
    for r in regs.values():
        for _, _, vs in r.pieces:
            assert vs[2] not in others_ref or r is not F
    # cyclic order: by angle about the dodecagon centre
    bd = sorted(bl, key=lambda v: math.atan2(v[1] / 1e6 - F.z[1], v[0] / 1e6 - F.z[0]))
    return F, bd, regs


def check_generators(R=3):
    """Each B-corner lies in exactly one core and one piece, both of the same A-site; each centre
    lies in exactly 3 pieces of 3 distinct A-sites (= 3 distinct generators)."""
    core_of, piece_of, cen = {}, {}, {}
    for t in ("A",):
        for i in range(-R, R + 1):
            for j in range(-R, R + 1):
                a = ("A", i, j)
                for _, b, pr in tips(a):
                    for v in pr:
                        assert v not in core_of
                        core_of[v] = a
                    u1, u2, c = piece_vertices(a, b)
                    for v in (u1, u2):
                        assert v not in piece_of
                        piece_of[v] = a
                    cen.setdefault(c, []).append(a)
    for v in core_of:
        if v in piece_of:
            assert piece_of[v] == core_of[v]
    inner = [c for c in cen if abs(c[2]) <= R - 2 and abs(c[3]) <= R - 2]
    for c in inner:
        assert len(cen[c]) == 3 and len(set(cen[c])) == 3
    return len(core_of), len(inner)


if __name__ == "__main__":
    F, bd, _ = check_tiling()
    print("F sites", F.sites)
    print("boundary (12, cyclic):", bd)
    print("generators:", check_generators())
