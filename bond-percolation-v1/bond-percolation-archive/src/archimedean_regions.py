#!/usr/bin/env python3
"""Task C2/T2+: bond percolation bounds for the Archimedean lattices (3,12^2), (4,8^2), (4,6,12)
by the substitution method, with multi-unit regions and exact rational certificates.
Spec and discussion: lab notes.  Machinery reused from kagome_regions.py
(frontier DP, tile gluing DP, NC(n) poset, Picard closure / max-flow, exact flow certificate).

References (exactly solved), each an i.i.d. bond model whose percolation status is decided
EXACTLY by the sign of an integer polynomial in its rational parameters:

* (3,12^2) -> martini lattice M(s,t) (down units "triangle + 3 bridges" replaced by 3-stars with
  arm s; up triangles at t).  M(s,t) is the triangular hyperlattice T with the planar generator
  "triangle (t) + 3 pendant arms (s)".  Bollobas-Riordan (2010), Cor. 2.3: H(p) percolates if
  p_ABC > p_empty and has exponential decay if p_ABC < p_empty.  For this generator
  p_ABC - p_empty = 2s^3t^3 - 3s^3t^2 - 3s^2t^3 + 3s^2t^2 + 3s^2t - 1 (Ziff 2006 surface;
  identity checked by sympy in --validate).
* (4,6,12) -> T with the generator G6(h,b,r) = A-hexagon (h) + its 3 double bridges (b) + 6 arms
  (r) to the 3 surrounding B-centres, i.e. (4,6,12) with every B-hexagon replaced by a 6-star.
  Same theorem; crit = p_ABC - p_empty of G6 (integer polynomial, computed by DP, checked by
  brute force and by the h = 1 honeycomb specialisation).
* (4,8^2) -> every square replaced by a 4-star (arm r), bridges b: by series reduction this is
  Z^2 bond percolation at r^2 b; crit = r^2 b - 1/2 (Kesten 1980; Harris 1960 for theta(1/2)=0).

Regions (each family tiles the lattice by translations; checked in --validate):
  3122: D (one down unit, t = p shared, n=3), R1/R2/R3 (1/2/3 hexagram-type tiles, n=6/10/12)
  488 : Q (one square, bridges shared, n=4), B{k}x{l} (k x l block of units, n = 2(k+l))
  4612: B (one B-hexagon, A-units shared, n=6), AB (A-unit + B-hexagon, n=8),
        F (the 6 units around a colour-0 face of the honeycomb, n=12)

Usage examples:
  python archimedean_regions.py --validate
  python archimedean_regions.py --lattice 3122 --region R1 --grid 0.80:0.84:0.005 --refine 2 --certify
  python archimedean_regions.py --lattice 488 --region B2x2 --grid 0.6:0.9:0.05 --refine 2 --certify
  python archimedean_regions.py --lattice 4612 --region AB --grid2 0.6:1:0.1,0.6:1:0.1 --refine 3
"""
from __future__ import annotations

import argparse
import hashlib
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

SQ3 = math.sqrt(3.0)


# =================================================================== units
class Unit:
    """A piece of the lattice: tips (vertices it shares with other units), the unsolved graph
    G = (edges, classes) (every class is evaluated at p) and the reference graph R = (edges,
    classes) (class c evaluated at reference parameter c).  xy: coordinates of the tips."""

    def __init__(self, key, tips, G, R, xy):
        self.key, self.tips, self.G, self.R, self.xy = key, list(tips), G, R, xy


def sizes_of(classes, ncls):
    return [classes.count(c) for c in range(ncls)]


# ------------------------------------------------------------------ (3,12^2) / martini
def unit_3122_tile(mn):
    """Hexagram-type tile of (3,12^2) (kagome tile with every down triangle decorated: triangle on
    new vertices + 3 bridges).  G classes: 0 up-triangle, 1 down-triangle, 2 bridge (all at p).
    R = martini tile of kagome_regions: class 0 = t (up triangles), class 1 = s (star arms)."""
    x = kr.tile_center(mn)
    E, C, tips = [], [], []
    for base, up in kr.triangles_at(x):
        a, b, c = kr.kag_triangle(base, up)
        tip = [v for v in (a, b, c) if (v[0] - 2 * x[0], v[1] - 2 * x[1]) not in kr.HEX_OFFS]
        tips.append(tip[0])
        if up:
            E += [(a, b), (b, c), (a, c)]
            C += [0, 0, 0]
        else:
            d = {v: ("d", base, v) for v in (a, b, c)}
            E += [(d[a], d[b]), (d[b], d[c]), (d[a], d[c])]
            C += [1, 1, 1]
            E += [(v, d[v]) for v in (a, b, c)]
            C += [2, 2, 2]
    eR, cR, tipsR = kr.tile_graph(mn, True)
    assert tipsR == tips
    return Unit(("T", mn), tips, (E, C), (eR, cR), {v: kr.cart(v) for v in tips})


def unit_3122_down(base):
    """One down unit (triangle + 3 bridges) of (3,12^2) at T-down-triangle `base`; reference:
    3-star (class 1 = s).  Its 3 tips are the up-side vertices."""
    a, b, c = kr.kag_triangle(base, False)
    d = {v: ("d", base, v) for v in (a, b, c)}
    E = [(d[a], d[b]), (d[b], d[c]), (d[a], d[c])] + [(v, d[v]) for v in (a, b, c)]
    C = [1, 1, 1, 2, 2, 2]
    ctr = ("c", base)
    eR = [(ctr, v) for v in (a, b, c)]
    return Unit(("D", base), [a, b, c], (E, C), (eR, [1, 1, 1]), {v: kr.cart(v) for v in (a, b, c)})


def unit_3122_up(base):
    """Up triangle (shared part when the reference keeps t = p)."""
    a, b, c = kr.kag_triangle(base, True)
    E = [(a, b), (b, c), (a, c)]
    return Unit(("U", base), [a, b, c], (E, [0, 0, 0]), (E, [0, 0, 0]),
                {v: kr.cart(v) for v in (a, b, c)})


# ------------------------------------------------------------------ (4,8^2) / Z^2 stars
def q_vert(i, j, k):
    return ("q", i, j, k % 4)


def q_xy(v):
    _, i, j, k = v
    return (i + 0.25 * math.cos(math.pi * k / 2), j + 0.25 * math.sin(math.pi * k / 2))


def unit_488(ij):
    """Square at Z^2 point (i,j) (corners k=0 E,1 N,2 W,3 S) + its E and N bridges.
    G classes: 0 square edge, 1 bridge.  R: 4-star (class 0 = r) + same bridges (class 1 = b).
    Tips: W and S corners, far ends of the E and N bridges."""
    i, j = ij
    sq = [(q_vert(i, j, k), q_vert(i, j, k + 1)) for k in range(4)]
    br = [(q_vert(i, j, 0), q_vert(i + 1, j, 2)), (q_vert(i, j, 1), q_vert(i, j + 1, 3))]
    ctr = ("qc", i, j)
    arms = [(ctr, q_vert(i, j, k)) for k in range(4)]
    tips = [q_vert(i, j, 2), q_vert(i, j, 3), q_vert(i + 1, j, 2), q_vert(i, j + 1, 3)]
    return Unit(("Q", ij), tips, (sq + br, [0] * 4 + [1] * 2), (arms + br, [0] * 4 + [1] * 2),
                {v: q_xy(v) for v in tips})


def unit_488_square(ij):
    i, j = ij
    sq = [(q_vert(i, j, k), q_vert(i, j, k + 1)) for k in range(4)]
    ctr = ("qc", i, j)
    arms = [(ctr, q_vert(i, j, k)) for k in range(4)]
    tips = [q_vert(i, j, k) for k in range(4)]
    return Unit(("S", ij), tips, (sq, [0] * 4), (arms, [0] * 4), {v: q_xy(v) for v in tips})


def unit_488_bridges(ij):
    i, j = ij
    br = [(q_vert(i, j, 0), q_vert(i + 1, j, 2)), (q_vert(i, j, 1), q_vert(i, j + 1, 3))]
    tips = sorted({v for e in br for v in e})
    return Unit(("Br", ij), tips, (br, [1, 1]), (br, [1, 1]), {v: q_xy(v) for v in tips})


def unit_488t(ij):
    """Unit of unit_488 with the T-hyperlattice reference: 4-star with arms at the E,N corners
    (class 0 = r1) and W,S corners (class 1 = r2), E and N bridges (class 2 = b), and the E-N
    square side kept (class 3 = y).  G as in unit_488 (0 square edge, 1 bridge)."""
    u = unit_488(ij)
    i, j = ij
    ctr = ("qc", i, j)
    arms = [(ctr, q_vert(i, j, k)) for k in range(4)]
    br = [(q_vert(i, j, 0), q_vert(i + 1, j, 2)), (q_vert(i, j, 1), q_vert(i, j + 1, 3))]
    side = [(q_vert(i, j, 0), q_vert(i, j, 1))]
    return Unit(("Qt", ij), u.tips, u.G, (arms + br + side, [0, 0, 1, 1, 2, 2, 3]), u.xy)


def unit_488t_square(ij):
    i, j = ij
    u = unit_488_square(ij)
    ctr = ("qc", i, j)
    arms = [(ctr, q_vert(i, j, k)) for k in range(4)]
    side = [(q_vert(i, j, 0), q_vert(i, j, 1))]
    return Unit(("St", ij), u.tips, u.G, (arms + side, [0, 0, 1, 1, 3]), u.xy)


def unit_488t_bridges(ij):
    u = unit_488_bridges(ij)
    return Unit(("Brt", ij), u.tips, u.G, (u.R[0], [2, 2]), u.xy)


def generator_488t():
    """Wedge generator of Z^2 seen as the triangular hyperlattice {v, v+e1, v+e2}, decorated:
    A = centre (0,0), arms (r1) to its E and N corners, E-N side (y), bridges (b) to the W corner
    of (1,0) and the S corner of (0,1), arms (r2) to the centres B = (1,0), C = (0,1)."""
    A, B, C = ("qc", 0, 0), ("qc", 1, 0), ("qc", 0, 1)
    E = [(A, q_vert(0, 0, 0)), (A, q_vert(0, 0, 1)),
         (q_vert(1, 0, 2), B), (q_vert(0, 1, 3), C),
         (q_vert(0, 0, 0), q_vert(1, 0, 2)), (q_vert(0, 0, 1), q_vert(0, 1, 3)),
         (q_vert(0, 0, 0), q_vert(0, 0, 1))]
    return E, [0, 0, 1, 1, 2, 2, 3], [A, B, C]


# ------------------------------------------------------------------ (4,6,12) / T-hyperlattice
RHO = 0.3


def site_xy(site):
    t, i, j = site
    x, y = SQ3 * i + SQ3 / 2 * j, 1.5 * j
    return (x, y + 1.0) if t == "B" else (x, y)


def h_vert(site, k):
    return ("h", site, k % 6)


def h_xy(v):
    _, site, k = v
    x, y = site_xy(site)
    return (x + RHO * math.cos(math.pi * k / 3), y + RHO * math.sin(math.pi * k / 3))


def a_nbrs(i, j):
    """(direction in degrees from A(i,j), B neighbour)."""
    return [(90, ("B", i, j)), (210, ("B", i, j - 1)), (330, ("B", i + 1, j - 1))]


def double_bridge(X, Y, theta):
    """The two parallel bridges of the honeycomb edge X->Y (direction theta, degrees)."""
    assert theta % 60 == 30
    return [(h_vert(X, (theta + 30) // 60), h_vert(Y, (theta + 150) // 60)),
            (h_vert(X, (theta - 30) // 60), h_vert(Y, (theta + 210) // 60))]


def hexagon(site):
    return [(h_vert(site, k), h_vert(site, k + 1)) for k in range(6)]


def unit_4612_A(ij):
    """A-hexagon + its 3 double bridges.  Classes (G and R): 0 hexagon, 1 bridge.
    Tips: the 6 B-hexagon vertices at the far ends of the bridges."""
    i, j = ij
    A = ("A", i, j)
    E, C, tips = hexagon(A), [0] * 6, []
    for th, B in a_nbrs(i, j):
        for e in double_bridge(A, B, th):
            E.append(e)
            C.append(1)
            tips.append(e[1])
    return Unit(("A", ij), tips, (E, C), (list(E), list(C)), {v: h_xy(v) for v in tips})


B_SQUARE_SIDES = ((4, 5), (0, 1), (2, 3))     # B-hexagon edges facing the H-edges at 270, 30, 150


def unit_4612_B(ij):
    """B-hexagon (G: 6 edges, class 0).  Reference: 6-star with centre ('cB', i, j) (arms class 2
    = r) plus the 3 B-hexagon edges that are sides of squares (class 3 = y); the 3 connector edges
    of the B-hexagon are removed.  With y = 0 this is the plain 6-star."""
    B = ("B",) + tuple(ij)
    E = hexagon(B)
    tips = [h_vert(B, k) for k in range(6)]
    ctr = ("cB",) + tuple(ij)
    side = [(h_vert(B, a), h_vert(B, b)) for a, b in B_SQUARE_SIDES]
    return Unit(("B", ij), tips, (E, [0] * 6),
                ([(ctr, v) for v in tips] + side, [2] * 6 + [3] * 3), {v: h_xy(v) for v in tips})


def generator_4612():
    """G6(h,b,r,y): A(0,0)-hexagon (h) + 3 double bridges (b) + 6 arms (r) to the 3 B-centres
    (terminals) + the 3 B-square sides (y) joining the two bridge ends at each B-hexagon.
    Returns (edges, classes, terminals)."""
    u = unit_4612_A((0, 0))
    E, C = list(u.G[0]), list(u.G[1])
    terms = []
    for th, B in a_nbrs(0, 0):
        ctr = ("cB",) + B[1:]
        terms.append(ctr)
        ends = []
        for e in double_bridge(("A", 0, 0), B, th):
            E.append((e[1], ctr))
            C.append(2)
            ends.append(e[1])
        E.append(tuple(ends))
        C.append(3)
        ks = sorted(v[2] for v in ends)
        assert tuple(ks) in B_SQUARE_SIDES, ks
    return E, C, terms


def generator_martini():
    E = [("a", "b"), ("b", "c"), ("a", "c"), ("a", "A"), ("b", "B"), ("c", "C")]
    return E, [0, 0, 0, 1, 1, 1], ["A", "B", "C"]


# =================================================================== reference criticality
class GenPoly:
    """crit = p_ABC - p_empty of a 3-terminal generator, as an exact class-count table.
    Evaluates on floats or Fractions (plain Python arithmetic)."""

    def __init__(self, E, C, terms, ncls):
        self.sizes = sizes_of(C, ncls)
        tab = kr.frontier_dp(E, C, terms, self.sizes)
        self.tab = tab
        self.pabc = tab.get((0, 0, 0), {})
        self.pnone = tab.get((0, 1, 2), {})
        self.arr = np.zeros(tuple(n + 1 for n in self.sizes))
        for ks, cnt in self.pabc.items():
            self.arr[ks] += cnt
        for ks, cnt in self.pnone.items():
            self.arr[ks] -= cnt

    def _ev(self, d, x):
        s = 0
        for ks, cnt in d.items():
            term = cnt
            for k, n, xi in zip(ks, self.sizes, x):
                if n:
                    term = term * xi ** k * (1 - xi) ** (n - k)
            s += term
        return s

    def __call__(self, x):
        if all(isinstance(xi, float) for xi in x):
            a = self.arr
            for n, xi in zip(self.sizes, x):
                k = np.arange(n + 1)
                a = np.tensordot(basis_vec(n, xi), a, axes=([0], [0]))
            return float(a)
        return self._ev(self.pabc, x) - self._ev(self.pnone, x)


def basis_vec(n, x):
    k = np.arange(n + 1)
    return x ** k * (1.0 - x) ** (n - k)


def crit_martini_formula(t, s):
    return 2 * s**3 * t**3 - 3 * s**3 * t**2 - 3 * s**2 * t**3 + 3 * s**2 * t**2 + 3 * s**2 * t - 1


# =================================================================== lattices
class Lattice:
    """name, reference class count, region builder, critical function on the reference class
    parameter vector, parameterisation (free -> full parameter vector, with one dependent
    coordinate solved from crit = 0)."""


class L3122(Lattice):
    name = "3122"
    title = "(3,12^2) bond vs martini"
    nG, nR = 3, 2                 # G classes: up-tri, down-tri, bridge;  R: t, s
    pnum = 0.7404208
    published = (0.740084, 0.740761)
    plo, phi = 0.70, 0.78
    regions = {"D": None, "R1": "R1", "R2": "R2", "R3": "R3"}

    def __init__(self):
        E, C, T = generator_martini()
        self.crit = GenPoly(E, C, T, 2)

    def units(self, region, shift=(0, 0)):
        if region == "D":
            return [unit_3122_down(shift)]
        tiles, _ = kr.REGIONS[region]
        return [unit_3122_tile((m + shift[0], n + shift[1])) for m, n in tiles]

    def translates(self, region, R):
        out = []
        if region == "D":
            for a in range(-R, R + 1):
                for b in range(-R, R + 1):
                    out.append(((a, b), [unit_3122_down((a, b)), unit_3122_up((a, b))]))
            return out
        tiles, (g1, g2) = kr.REGIONS[region]
        for a in range(-R, R + 1):
            for b in range(-R, R + 1):
                sh = (a * g1[0] + b * g2[0], a * g1[1] + b * g2[1])
                out.append(((a, b), self.units(region, sh)))
        return out

    def pdep(self, region):
        return region == "D"

    def nfree(self, region):
        return 0 if region == "D" else 1

    def full(self, region, free, p, dep):
        """class-parameter vector (t, s)."""
        if region == "D":
            return (p, dep)          # t = p shared; s dependent
        return (dep, free[0])        # s free, t dependent

    def dep_index(self, region):
        return 1 if region == "D" else 0


class L488(Lattice):
    name = "488"
    title = "(4,8^2) bond vs Z^2 with 4-stars"
    nG, nR = 2, 2                 # G: square, bridge;  R: r (arm), b (bridge)
    pnum = 0.676803
    published = (0.653204, 0.696118)
    plo, phi = 0.55, 0.80

    def __init__(self):
        self.crit = lambda x: x[0] * x[0] * x[1] - Fraction(1, 2) if isinstance(x[0], Fraction) \
            else x[0] * x[0] * x[1] - 0.5

    @staticmethod
    def block(region):
        k, l = region[1:].split("x")
        return int(k), int(l)

    def units(self, region, shift=(0, 0)):
        if region == "Q":
            return [unit_488_square(shift)]
        k, l = self.block(region)
        return [unit_488((shift[0] + a, shift[1] + b)) for b in range(l) for a in range(k)]

    def translates(self, region, R):
        out = []
        if region == "Q":
            for a in range(-R, R + 1):
                for b in range(-R, R + 1):
                    out.append(((a, b), [unit_488_square((a, b)), unit_488_bridges((a, b))]))
            return out
        k, l = self.block(region)
        for a in range(-R, R + 1):
            for b in range(-R, R + 1):
                out.append(((a, b), self.units(region, (a * k, b * l))))
        return out

    def pdep(self, region):
        return region == "Q"

    def nfree(self, region):
        return 0 if region == "Q" else 1

    def full(self, region, free, p, dep):
        if region == "Q":
            return (dep, p)          # bridges shared at p, r dependent
        return (dep, free[0])        # b free, r dependent

    def dep_index(self, region):
        return 0


class L488T(L488):
    """(4,8^2) vs the T-hyperlattice reference: Z^2 = triangular hyperlattice with the wedge
    generator; squares -> 4-stars keeping the E-N side.  Params (r1, r2, b, y); with y = 0 this is
    Z^2 at r1*b*r2."""
    name = "488t"
    title = "(4,8^2) bond vs T-hyperlattice (decorated wedge generator)"
    nG, nR = 2, 4

    def __init__(self):
        E, C, T = generator_488t()
        self.crit = GenPoly(E, C, T, 4)

    def units(self, region, shift=(0, 0)):
        if region == "Q":
            return [unit_488t_square(shift)]
        k, l = self.block(region)
        return [unit_488t((shift[0] + a, shift[1] + b)) for b in range(l) for a in range(k)]

    def translates(self, region, R):
        out = []
        if region == "Q":
            for a in range(-R, R + 1):
                for b in range(-R, R + 1):
                    out.append(((a, b), [unit_488t_square((a, b)), unit_488t_bridges((a, b))]))
            return out
        return L488.translates(self, region, R)

    def nfree(self, region):
        return 2 if region == "Q" else 3

    def full(self, region, free, p, dep):
        if region == "Q":
            return (dep, free[0], p, free[1])       # (r1 dep, r2, b = p shared, y)
        return (dep, free[0], free[1], free[2])     # (r1 dep, r2, b, y)


def a_sites_of_face(u, v):
    """The 6 honeycomb sites around the face with centre F(u,v) = (0,-1) + u(sqrt3,0) +
    v(sqrt3/2,3/2): found by distance (integer search window)."""
    fx, fy = SQ3 * u + SQ3 / 2 * v, -1.0 + 1.5 * v
    out = []
    for t in ("A", "B"):
        for i in range(u - 3, u + 4):
            for j in range(v - 3, v + 4):
                x, y = site_xy((t, i, j))
                if abs(math.hypot(x - fx, y - fy) - 1.0) < 1e-9:
                    out.append((t, i, j))
    assert len(out) == 6, (u, v, out)
    # cyclic order around the face (A, B alternate), so that the gluing DP keeps few live tips
    out.sort(key=lambda st: math.atan2(site_xy(st)[1] - fy, site_xy(st)[0] - fx))
    return out


class L4612(Lattice):
    """Reference: T-hyperlattice with generator G6(h,b,r,y) (B-hexagons -> 6-star + square sides)."""
    name = "4612"
    title = "(4,6,12) bond vs T-hyperlattice with generator G6(h,b,r,y)"
    nG, nR = 2, 4                 # G: hexagon edge, bridge;  R: h, b, r, y
    pnum = 0.693734
    published = (0.667100, 0.708921)
    plo, phi = 0.55, 0.85
    use_y = True

    def __init__(self):
        E, C, T = generator_4612()
        self.crit = GenPoly(E, C, T, 4)

    def units(self, region, shift=(0, 0)):
        i, j = shift
        if region == "B":
            return [unit_4612_B((i, j))]
        if region == "AB":
            return [unit_4612_A((i, j)), unit_4612_B((i, j))]
        if region == "F":
            us = []
            for t, a, b in a_sites_of_face(i, j):
                us.append(unit_4612_A((a, b)) if t == "A" else unit_4612_B((a, b)))
            return us
        raise KeyError(region)

    def translates(self, region, R):
        out = []
        for a in range(-R, R + 1):
            for b in range(-R, R + 1):
                if region == "B":
                    out.append(((a, b), [unit_4612_B((a, b)), unit_4612_A((a, b))]))
                elif region == "AB":
                    out.append(((a, b), self.units("AB", (a, b))))
                else:   # colour-0 faces: (u,v) = a(1,1) + b(-1,2)
                    out.append(((a, b), self.units("F", (a - b, a + 2 * b))))
        return out

    def pdep(self, region):
        return region == "B"

    def nfree(self, region):
        return (1 if self.use_y else 0) if region == "B" else (3 if self.use_y else 2)

    def full(self, region, free, p, dep):
        y = free[-1] if self.use_y else 0
        if region == "B":
            return (p, p, dep, y)
        return (free[0], free[1], dep, y)


class L4612S(L4612):
    """Plain-star reference (y = 0): (4,6,12) with B-hexagons -> 6-stars."""
    name = "4612s"
    title = "(4,6,12) bond vs T-hyperlattice with generator G6(h,b,r,0)"
    use_y = False


LATTICES = {"3122": L3122, "488": L488, "488t": L488T, "4612": L4612, "4612s": L4612S}


# =================================================================== regions
class GenRegion:
    """Region = list of units; tables by frontier DP per unit; composition by kr.glue; NC(n)."""

    def __init__(self, lat, region, verbose=False):
        t0 = time.time()
        self.lat, self.name = lat, "%s:%s" % (lat.name, region)
        self.region = region
        self.units = lat.units(region)
        cnt = {}
        for u in self.units:
            for v in u.tips:
                cnt[v] = cnt.get(v, 0) + 1
        assert max(cnt.values()) <= 2
        bnd = [v for v, k in cnt.items() if k == 1]
        xy = {}
        for u in self.units:
            xy.update(u.xy)
        cx = sum(xy[v][0] for v in bnd) / len(bnd)
        cy = sum(xy[v][1] for v in bnd) / len(bnd)
        bnd.sort(key=lambda v: math.atan2(xy[v][1] - cy, xy[v][0] - cx))
        self.boundary = bnd
        self.n = len(bnd)
        self.tabG, self.tabR = [], []
        for u in self.units:
            sG = sizes_of(u.G[1], lat.nG)
            sR = sizes_of(u.R[1], lat.nR)
            dG = kr.frontier_dp(u.G[0], u.G[1], u.tips, sG)
            dR = kr.frontier_dp(u.R[0], u.R[1], u.tips, sR)
            for part in set(dG) | set(dR):
                dG.setdefault(part, {})
                dR.setdefault(part, {})
            self.tabG.append(kr.TileTable(dG, sG))
            self.tabR.append(kr.TileTable(dR, sR))
        t1 = time.time()
        self.stages, final = kr.glue([t.parts for t in self.tabG], [u.tips for u in self.units],
                                     self.boundary)
        t2 = time.time()
        self.poset = kr.NCPoset(self.n)
        for r in final:
            assert kr.is_noncrossing_fast(r), "realised partition is crossing: %r" % (r,)
        self.final_idx = self.poset.index_of(final)
        self.n_realised = len(final)
        self.log = ("%s: n=%d boundary vertices, %d units, unit tables %s (frontier DP %.2fs); "
                    "gluing %.2fs; realised partitions %d of NC(%d)=%d; poset %d covers (%.2fs)"
                    % (self.name, self.n, len(self.units), [len(t.parts) for t in self.tabG],
                       t1 - t0, t2 - t1, self.n_realised, self.n, self.poset.N, self.poset.M,
                       time.time() - t2))
        if verbose:
            print(self.log, flush=True)

    # laws
    def G_float(self, p):
        return kr.Region._propagate_float(self, [t.eval_float([p] * self.lat.nG) for t in self.tabG])

    def R_float(self, params):
        return kr.Region._propagate_float(self, [t.eval_float(list(params)) for t in self.tabR])

    def _exact(self, tabs, params):
        vs, den = [], 1
        for t in tabs:
            v, d = t.eval_exact(params)
            vs.append(v)
            den *= d
        return kr.Region._propagate_exact(self, vs), den

    def G_exact(self, p):
        return self._exact(self.tabG, [p] * self.lat.nG)

    def R_exact(self, params):
        return self._exact(self.tabR, list(params))

    def digest(self):
        h = hashlib.sha256()
        for t in self.tabG + self.tabR:
            h.update(t.digest().encode())
        for A, Tt, O, n in self.stages:
            h.update(A.tobytes())
            h.update(Tt.tobytes())
            h.update(O.tobytes())
        h.update(self.final_idx.astype(np.int64).tobytes())
        return h.hexdigest()


# =================================================================== reference parameters
def solve_dep(lat, region, free, p, kind):
    """Float: dependent coordinate on crit = 0 (crit is increasing in it: p_ABC is increasing and
    p_empty decreasing in every bond parameter).  If the reference is subcritical even at
    dep = 1 (lower bounds) the extreme value 1 is returned (likewise 0 for upper bounds when it is
    supercritical even at dep = 0).  None if no admissible value exists."""
    def g(d):
        return lat.crit(lat.full(region, free, p, d))
    if kind == "lower" and g(1.0) < 0:
        return 1.0
    if kind == "upper" and g(0.0) > 0:
        return 0.0
    if g(1.0) <= 0 or g(0.0) >= 0:
        return None
    lo, hi = 0.0, 1.0
    for _ in range(64):
        mid = (lo + hi) / 2
        if g(mid) < 0:
            lo = mid
        else:
            hi = mid
    return (lo + hi) / 2


def rational_ref(lat, region, free_frac, p_frac, kind, den=10**12):
    """Exact reference parameter vector with crit < 0 (lower: exponential decay) or crit > 0
    (upper: percolation), checked in exact rational arithmetic."""
    d = solve_dep(lat, region, [float(x) for x in free_frac], float(p_frac), kind)
    assert d is not None
    step = Fraction(1, den)
    if d in (0.0, 1.0):
        x = Fraction(int(d))
    elif kind == "lower":
        x = Fraction(math.floor(d * den) - 1, den)
        while lat.crit(lat.full(region, free_frac, p_frac, x)) >= 0:
            x -= step
    else:
        x = Fraction(math.ceil(d * den) + 1, den)
        while lat.crit(lat.full(region, free_frac, p_frac, x)) <= 0:
            x += step
    assert 0 <= x <= 1
    params = tuple(Fraction(v) for v in lat.full(region, free_frac, p_frac, x))
    c = lat.crit(params)
    assert (c < 0) if kind == "lower" else (c > 0)
    return params, c


# =================================================================== bounds
def solve_bound(reg, solver, kind, free, cuts, delta=1e-10, tol=1e-12, max_iter=80):
    """Best p for fixed free reference parameters.  If the reference depends on p (regions with
    a shared part), plain bisection with one max-flow per step; else the cutting-plane bisection
    of kagome_regions.solve_bound.  Returns (p_verified, n_flows) or (None, n)."""
    lat, region = reg.lat, reg.region
    lo, hi = lat.plo, lat.phi
    nflows = 0
    if lat.pdep(region):
        def holds(p):
            nonlocal nflows
            d = solve_dep(lat, region, free, p, kind)
            if d is None:
                return False
            Q = reg.R_float(lat.full(region, free, p, d))
            P = reg.G_float(p)
            w = (Q - P) if kind == "lower" else (P - Q)
            nflows += 1
            return solver.solve(kr.float_weights(w, reg.poset.bottom)).minval >= 0
        grid = [lo + k * (hi - lo) / 40 for k in range(41)]
        hs = [holds(x) for x in grid]
        if kind == "lower":
            if not hs[0] or all(hs):
                return None, nflows
            k = hs.index(False)
            a, b = grid[k - 1], grid[k]
        else:
            if not hs[-1] or all(hs):
                return None, nflows
            k = len(hs) - 1 - hs[::-1].index(False)
            a, b = grid[k], grid[k + 1]
        while b - a > 1e-10:
            m = (a + b) / 2
            h = holds(m)
            if kind == "lower":
                a, b = (m, b) if h else (a, m)
            else:
                a, b = (a, m) if h else (m, b)
        return (a if kind == "lower" else b), nflows
    d = solve_dep(lat, region, free, None, kind)
    if d is None:
        return None, 0
    Q = reg.R_float(lat.full(region, free, None, d))
    for _ in range(max_iter):
        if cuts:
            qU = np.array([Q[U].sum() for U in cuts])

            def ok(p):
                P = reg.G_float(p)
                pU = np.array([P[U].sum() for U in cuts])
                return bool(np.all(pU <= qU)) if kind == "lower" else bool(np.all(pU >= qU))
            a, b = lo, hi
            if kind == "lower" and not ok(a):
                return None, nflows
            if kind == "upper" and not ok(b):
                return None, nflows
            while b - a > tol:
                m = (a + b) / 2
                if kind == "lower":
                    a, b = (m, b) if ok(m) else (a, m)
                else:
                    a, b = (a, m) if ok(m) else (m, b)
            pF = a if kind == "lower" else b
        else:
            pF = hi if kind == "lower" else lo
        ptest = pF - delta if kind == "lower" else pF + delta
        P = reg.G_float(ptest)
        w = (Q - P) if kind == "lower" else (P - Q)
        res = solver.solve(kr.float_weights(w, reg.poset.bottom))
        nflows += 1
        if res.minval >= 0:
            return ptest, nflows
        U = np.asarray(res.U, dtype=bool)
        if any(np.array_equal(U, c) for c in cuts):
            delta *= 10
            if delta > 1e-7:
                raise RuntimeError("cut already in family at %r" % ptest)
            continue
        cuts.append(U)
    raise RuntimeError("no convergence")


def certify(reg, solver, kind, free_strs, p_frac, K=kr.KEXACT):
    t0 = time.time()
    lat, region = reg.lat, reg.region
    free = [Fraction(x) for x in free_strs]
    params, cval = rational_ref(lat, region, free, p_frac, kind)
    Pn, Pd = reg.G_exact(p_frac)
    Qn, Qd = reg.R_exact(params)
    assert sum(Pn) == Pd and sum(Qn) == Qd, "laws do not sum to 1"
    den = Pd * Qd
    if kind == "lower":
        nums = [q * Pd - pp * Qd for q, pp in zip(Qn, Pn)]
    else:
        nums = [pp * Qd - q * Pd for q, pp in zip(Qn, Pn)]
    W = [(x << K) // den for x in nums]
    W[reg.poset.bottom] = 1 << (K + 1)
    Wnp = np.array(W, dtype=np.int64)
    assert all(int(a) == b for a, b in zip(Wnp.tolist(), W))
    res = solver.solve(Wnp)
    ok, fh = False, None
    if res.minval >= 0:
        fl = np.asarray(res.flow, dtype=np.int64) if isinstance(res.flow, np.ndarray) \
            else np.array([int(x) for x in res.flow], dtype=np.int64)
        ok = kr.verify_flow(reg.poset.N, reg.poset.lo, reg.poset.hi, Wnp, fl)
        if ok and reg.poset.M <= 3_000_000:
            ok = kr.verify_flow(reg.poset.N, reg.poset.lo, reg.poset.hi, W, [int(x) for x in fl])
        fh = hashlib.sha256(fl.tobytes()).hexdigest()[:16]
    else:
        assert kr.verify_cut(reg.poset.lo, reg.poset.hi, W, res.U, res.minval)
    return {"kind": kind, "p": p_frac, "params": params, "crit": cval, "ok": ok, "K": K,
            "minval": res.minval, "flow_sha": fh, "secs": time.time() - t0,
            "W_sha": hashlib.sha256(Wnp.tobytes()).hexdigest()[:16]}


def fmt_cert(c):
    return ("%s bound p* = %s = %.10f  [reference params %s; crit = %+.3e (%s)]  K=%d  %s  "
            "(flow sha256[:16] %s, W sha256[:16] %s, %.1fs)"
            % (c["kind"], c["p"], float(c["p"]), ", ".join(str(x) for x in c["params"]),
               float(c["crit"]), "exp. decay" if c["crit"] < 0 else "percolates", c["K"],
               "VERIFIED" if c["ok"] else "FAILED (min %d)" % c["minval"], c["flow_sha"],
               c["W_sha"], c["secs"]))


# =================================================================== optimisation
def frange(spec):
    a, b, st = (Fraction(x) for x in spec.split(":"))
    out, x = [], a
    while x <= b + st / 1000:
        out.append(x)
        x += st
    return out


def fstr(x):
    s = ("%.9f" % float(x)).rstrip("0")
    return s + "0" if s.endswith(".") else s


def optimise(reg, solver, kind, grids, refine, log, step0=None, diag=False, topk=1):
    """grids: list (one per free coordinate) of candidate values.  Grid search, then from each of
    the `topk` best grid points `refine` rounds of a shrinking pattern search (coordinate moves,
    or all 3^nf - 1 moves with diag=True).  Returns dict free-tuple -> p (verified float)."""
    import itertools
    lat = reg.lat
    nf = lat.nfree(reg.region)
    cuts = [np.arange(reg.poset.N) == reg.poset.top, np.arange(reg.poset.N) != reg.poset.bottom]
    res = {}
    better = (lambda a, b: a > b) if kind == "lower" else (lambda a, b: a < b)

    def run(pt):
        key = tuple(fstr(x) for x in pt)
        if key in res:
            return key
        t0 = time.time()
        p, nfl = solve_bound(reg, solver, kind, [float(x) for x in key], cuts)
        res[key] = p
        log("  %s %s free=%s  p=%s  flows=%d cuts=%d %.1fs"
            % (reg.name, kind, ",".join(key), "%.9f" % p if p is not None else "none", nfl,
               len(cuts), time.time() - t0))
        return key

    if nf == 0:
        run(())
        return res
    pts = [()]
    for g in grids:
        pts = [q + (x,) for q in pts for x in g]
    for pt in pts:
        run(pt)
    steps0 = [abs(float(g[1] - g[0])) if len(g) > 1 else 0.01 for g in grids]
    if step0:
        steps0 = [step0 * 4] * nf
    if diag:
        moves = [m for m in itertools.product((-1, 0, 1), repeat=nf) if any(m)]
    else:
        moves = [tuple(sg if k == i else 0 for k in range(nf)) for i in range(nf) for sg in (-1, 1)]
    good = sorted((k for k, v in res.items() if v is not None),
                  key=lambda k: res[k], reverse=(kind == "lower"))
    starts = []
    for k in good:          # distinct starts (not grid neighbours of an earlier start)
        if all(max(abs(float(a) - float(b)) / max(st, 1e-12) for a, b, st in zip(k, s0, steps0))
               > 1.01 for s0 in starts):
            starts.append(k)
        if len(starts) >= topk:
            break
    for b in starts:
        steps = list(steps0)
        for _ in range(refine):
            steps = [x / 4 for x in steps]
            while True:
                nb = b
                for m in moves:
                    pt = [float(x) + d * st for x, d, st in zip(b, m, steps)]
                    if not all(0 <= x <= 1 for x in pt):
                        continue
                    k = run(pt)
                    if res[k] is not None and better(res[k], res[nb]):
                        nb = k
                if nb == b:
                    break
                b = nb
    return res


# =================================================================== validation
BASE = {"3122": "3122", "488": "488", "488t": "488", "4612": "4612", "4612s": "4612"}


def lattice_checks(lat, region, log, R=3, win=2.5):
    """Tiling checks for the substitution argument: translates are edge-disjoint (G and R); the
    vertices a translate shares with others are exactly its boundary (same for G and R); every
    tip lies in exactly 2 units; local structure of the union (degree 3 and the vertex type)."""
    tr = lat.translates(region, R)
    reg_bnd = None
    for which in ("G", "R"):
        owner, vown, deg = {}, {}, {}
        for key, units in tr:
            for u in units:
                E = u.G[0] if which == "G" else u.R[0]
                for (a, b) in E:
                    e = frozenset((a, b))
                    assert e not in owner, ("edge twice", which, e)
                    owner[e] = key
                    for w in (a, b):
                        vown.setdefault(w, set()).add(key)
                        deg[w] = deg.get(w, 0) + 1
        center = [units for key, units in tr if key == (0, 0)][0]
        cverts = set()
        for u in center:
            for e in (u.G[0] if which == "G" else u.R[0]):
                cverts |= set(e)
        shared = {v for v in cverts if len(vown[v]) > 1}
        # the region's boundary as GenRegion defines it (units of the region proper)
        own = lat.units(region)
        cnt = {}
        for u in own:
            for v in u.tips:
                cnt[v] = cnt.get(v, 0) + 1
        bnd = {v for v, k in cnt.items() if k == 1}
        if len(center) > len(own):      # shared part (identical in G and R) is its own region
            extra = center[len(own):]
            for u in extra:
                for v in u.tips:
                    pass
            # vertices of the region proper shared with anything else
            rverts = set()
            for u in own:
                for e in (u.G[0] if which == "G" else u.R[0]):
                    rverts |= set(e)
            ext = set()
            for key, units in tr:
                for u in (units if key != (0, 0) else extra):
                    for e in (u.G[0] if which == "G" else u.R[0]):
                        ext |= set(e)
            shared = rverts & ext
        assert shared == bnd, (lat.name, region, which, len(shared), len(bnd))
        if which == "G":
            reg_bnd = bnd
            # local structure of the unsolved lattice in the interior of the window
            adj = {}
            for e in owner:
                a, b = tuple(e)
                adj.setdefault(a, set()).add(b)
                adj.setdefault(b, set()).add(a)
            xyv = {}
            for key, units in tr:
                for u in units:
                    for e in u.G[0]:
                        for w in e:
                            xyv[w] = vertex_xy(w)
            cx = sum(x for x, _ in xyv.values()) / len(xyv)
            cy = sum(y for _, y in xyv.values()) / len(xyv)
            rad = min(max(abs(x - cx) for x, _ in xyv.values()),
                      max(abs(y - cy) for _, y in xyv.values()))
            inner = [v for v, (x, y) in xyv.items() if math.hypot(x - cx, y - cy) < rad / win]
            base = BASE[lat.name]
            want = {"3122": {3: 1}, "488": {4: 1}, "4612": {4: 1, 6: 1}}[base]
            for v in inner:
                assert len(adj[v]) == 3, ("degree", v)
                cyc = short_cycles_through(adj, v, {"3122": 11, "488": 7, "4612": 7}[base])
                assert cyc == want, (lat.name, v, cyc)
            nin = len(inner)
        else:
            assert bnd == reg_bnd
    log("  [geometry] %s region %s: %d translates edge-disjoint (unsolved and reference); vertices "
        "shared with other translates = the %d boundary vertices (same for both); %d interior "
        "window vertices have degree 3 and vertex type %s (all simple cycles of length <= 11/7/7)"
        % (lat.name, region, len(tr), len(reg_bnd), nin,
           {"3122": "3.12.12", "488": "4.8.8", "4612": "4.6.12"}[BASE[lat.name]]))


def generator_copy(name, ij):
    """The reference generator attached to hyperedge ij of the triangular hyperlattice
    (edges, terminals), in lattice coordinates."""
    i, j = ij
    if name == "488t":
        A, B, C = ("qc", i, j), ("qc", i + 1, j), ("qc", i, j + 1)
        E = [(A, q_vert(i, j, 0)), (A, q_vert(i, j, 1)), (q_vert(i + 1, j, 2), B),
             (q_vert(i, j + 1, 3), C), (q_vert(i, j, 0), q_vert(i + 1, j, 2)),
             (q_vert(i, j, 1), q_vert(i, j + 1, 3)), (q_vert(i, j, 0), q_vert(i, j, 1))]
        return E, [A, B, C]
    if name in ("4612", "4612s"):
        u = unit_4612_A((i, j))
        E = list(u.G[0])
        T = []
        for th, B in a_nbrs(i, j):
            ctr = ("cB",) + B[1:]
            T.append(ctr)
            ends = [e[1] for e in double_bridge(("A", i, j), B, th)]
            E += [(w, ctr) for w in ends]
            E.append(tuple(ends))          # (closed with probability 1 when y = 0, "4612s")
        return E, T
    if name == "3122":            # martini: up triangle + arms to the 3 star centres
        tri = kr.kag_triangle((i, j), True)
        E = [(tri[0], tri[1]), (tri[1], tri[2]), (tri[0], tri[2])]
        T = []
        for v in tri:
            for bi in range(i - 2, i + 3):
                for bj in range(j - 2, j + 3):
                    if v in kr.kag_triangle((bi, bj), False):
                        E.append((("c", (bi, bj)), v))
                        T.append(("c", (bi, bj)))
        assert len(T) == 3
        return E, T
    raise KeyError(name)


def reference_checks(lat, region, log, R=3):
    """The reference lattice (union of the reference regions) is exactly the triangular
    hyperlattice with the stated generator: generator copies are edge-disjoint and, away from
    the window edge, their union equals the union of the reference edges.  Also: every terminal
    (hyperlattice vertex) lies in exactly 3 generator copies and the copies' terminals form
    the triangles {v, v+a, v+b} of one orientation (checked through the index pattern)."""
    Redges, Rcls = set(), {}
    for key, units in lat.translates(region, R):
        for u in units:
            for e, c in zip(*u.R):
                Redges.add(frozenset(e))
                Rcls[frozenset(e)] = c
    # the generator whose p_ABC - p_empty is used as crit has the same edges AND classes
    if lat.name != "3122":
        gE, gC, gT = generator_488t() if lat.name == "488t" else generator_4612()
        cE, cT = generator_copy(lat.name, (0, 0))
        assert {frozenset(e) for e in gE} == {frozenset(e) for e in cE} and gT == cT
        for e, c in zip(gE, gC):
            assert Rcls[frozenset(e)] == c, ("class mismatch", e)
    xy = {}
    for e in Redges:
        for w in e:
            xy[w] = vertex_xy(w)
    cx = sum(x for x, _ in xy.values()) / len(xy)
    cy = sum(y for _, y in xy.values()) / len(xy)
    rad = min(max(abs(x - cx) for x, _ in xy.values()), max(abs(y - cy) for _, y in xy.values()))
    marked, tcount = {}, {}
    span = 8 * R + 8
    for i in range(-span, span + 1):
        for j in range(-span, span + 1):
            E, T = generator_copy(lat.name, (i, j))
            for e in E:
                fe = frozenset(e)
                assert fe not in marked, "generator copies overlap"
                marked[fe] = (i, j)
            for t in T:
                tcount[t] = tcount.get(t, 0) + 1
    inner = rad / 2.5
    ninner = 0
    for e in Redges:
        if all(math.hypot(xy[w][0] - cx, xy[w][1] - cy) < inner for w in e):
            assert e in marked, ("reference edge not in a generator", tuple(e))
            ninner += 1
    for e in marked:
        if all(w in xy and math.hypot(xy[w][0] - cx, xy[w][1] - cy) < inner for w in e):
            assert e in Redges, "generator edge missing from the reference"
    full = [t for t, c in tcount.items() if t in xy and
            math.hypot(xy[t][0] - cx, xy[t][1] - cy) < inner]
    assert full and all(tcount[t] == 3 for t in full)
    log("  [reference] %s region %s: the %d reference edges near the centre are exactly the union "
        "of edge-disjoint generator copies; each of the %d hyperlattice vertices there lies in 3 "
        "copies; the crit generator has the same edges and classes as the reference regions"
        % (lat.name, region, ninner, len(full)))


def vertex_xy(v):
    if v[0] == "q":
        return q_xy(v)
    if v[0] == "qc":
        return (float(v[1]), float(v[2]))
    if v[0] == "cB":
        return site_xy(("B", v[1], v[2]))
    if v[0] == "c":
        a, b, c = kr.kag_triangle(v[1], False)
        return (sum(kr.cart(z)[0] for z in (a, b, c)) / 3, sum(kr.cart(z)[1] for z in (a, b, c)) / 3)
    if v[0] == "h":
        return h_xy(v)
    if v[0] == "d":                      # (3,12^2) down-side copy: slightly towards the centre
        _, base, w = v
        a, b, c = kr.kag_triangle(base, False)
        cx = sum(kr.cart(z)[0] for z in (a, b, c)) / 3
        cy = sum(kr.cart(z)[1] for z in (a, b, c)) / 3
        x, y = kr.cart(w)
        return (0.6 * x + 0.4 * cx, 0.6 * y + 0.4 * cy)
    return kr.cart(v)


def short_cycles_through(adj, v, L):
    """Number of simple cycles of each length <= L through v (as a dict length -> count)."""
    out = {}

    def dfs(u, path, seen):
        for w in adj[u]:
            if w == v and len(path) >= 3:
                out[len(path)] = out.get(len(path), 0) + 1
            elif w not in seen and len(path) < L:
                seen.add(w)
                path.append(w)
                dfs(w, path, seen)
                path.pop()
                seen.discard(w)
    dfs(v, [v], {v})
    return {k: c // 2 for k, c in out.items()}      # each cycle traversed in 2 directions


def brute_unit_check(u, ncls, which, log=None):
    import substitution as sb
    E, C = (u.G if which == "G" else u.R)
    verts = sorted({w for e in E for w in e}, key=repr)
    vid = {w: i for i, w in enumerate(verts)}
    tab, _ = sb.region_table(len(verts), [(vid[a], vid[b]) for a, b in E], C,
                             [vid[w] for w in u.tips])
    # region_table pads classes to max(C)+1; compare after re-indexing
    sizes = sizes_of(C, ncls)
    dp = kr.frontier_dp(E, C, u.tips, sizes)
    m = max(C) + 1
    dp2 = {k: {ks[:m]: c for ks, c in d.items()} for k, d in dp.items()}
    assert {k: dict(v) for k, v in tab.items()} == dp2, "frontier DP != brute force"
    return len(dp)


def validate(log, heavy=False):
    t0 = time.time()
    import sympy as sp
    # --- critical polynomials (sympy, exact)
    s, t, h, b, r = sp.symbols("s t h b r")
    lm = L3122()
    E, C, T = generator_martini()
    pol = sum(c * t**k0 * (1 - t)**(3 - k0) * s**k1 * (1 - s)**(3 - k1)
              for (k0, k1), c in lm.crit.pabc.items()) - \
        sum(c * t**k0 * (1 - t)**(3 - k0) * s**k1 * (1 - s)**(3 - k1)
            for (k0, k1), c in lm.crit.pnone.items())
    assert sp.expand(pol - crit_martini_formula(t, s)) == 0
    log("  [crit] martini generator: p_ABC - p_empty == 2s^3t^3-3s^3t^2-3s^2t^3+3s^2t^2+3s^2t-1 "
        "(sympy, exact); s=1 -> t^3-3t+1 up to sign; t=1 -> 1-3s^2+s^3 up to sign")
    assert sp.expand(crit_martini_formula(t, 1) + (t**3 - 3 * t + 1)) == 0
    assert sp.expand(crit_martini_formula(1, s) - (-s**3 + 3 * s**2 - 1)) == 0
    l6 = L4612()
    sz = l6.crit.sizes
    y = sp.symbols("y")
    X = (h, b, r, y)

    def sym(d):
        return sum(c * sp.Mul(*[X[i]**k * (1 - X[i])**(sz[i] - k) for i, k in enumerate(ks)])
                   for ks, c in d.items())
    P6 = sp.expand(sym(l6.crit.pabc) - sym(l6.crit.pnone))
    # h = 1: the A-hexagon is one point P; each terminal C is joined to P by a Wheatstone bridge
    # (P-u1 b, P-u2 b, u1-C r, u2-C r, u1-u2 y); the hyperlattice is then the honeycomb with bond
    # probability q = two-terminal reliability, critical iff q^3 - 3q^2 + 1 = 0.
    import itertools
    wq = 0
    for st in itertools.product((0, 1), repeat=5):
        e = [("P", "u1"), ("P", "u2"), ("u1", "C"), ("u2", "C"), ("u1", "u2")]
        pr = [b, b, r, r, y]
        w = sp.Integer(1)
        par = {v: v for v in ("P", "u1", "u2", "C")}

        def fd(v):
            while par[v] != v:
                v = par[v]
            return v
        for (u_, v_), o, x in zip(e, st, pr):
            w *= x if o else (1 - x)
            if o:
                par[fd(u_)] = fd(v_)
        if fd("P") == fd("C"):
            wq += w
    assert sp.expand(P6.subs(h, 1) - (-(wq**3 - 3 * wq**2 + 1))) == 0
    q = 1 - (1 - b * r)**2
    assert sp.expand(P6.subs(h, 1).subs(y, 0) - (-(q**3 - 3 * q**2 + 1))) == 0
    poly = sp.Poly(P6, h, b, r, y)
    log("  [crit] (4,6,12) generator G6(h,b,r,y): p_ABC - p_empty is an integer polynomial with "
        "%d terms, total degree %d; at h=1 it equals -(q^3-3q^2+1), q = Wheatstone-bridge "
        "reliability (= 1-(1-br)^2 at y=0), i.e. the honeycomb bond surface q_c = 1-2 sin(pi/18) "
        "(sympy, exact)" % (len(poly.terms()), poly.total_degree()))
    E6, C6, T6 = generator_4612()
    idx = list(range(len(E6)))
    random.Random(5).shuffle(idx)
    assert kr.frontier_dp([E6[i] for i in idx], [C6[i] for i in idx], T6, sz) == l6.crit.tab
    log("  [crit] (4,6,12) generator table invariant under a random edge order")
    if heavy:
        # brute force of the generator (2^21 configurations)
        import substitution as sb
        verts = sorted({w for e in E6 for w in e}, key=repr)
        vid = {w: i for i, w in enumerate(verts)}
        tab, _ = sb.region_table(len(verts), [(vid[a], vid[b_]) for a, b_ in E6], C6,
                                 [vid[w] for w in T6])
        assert {k: dict(v) for k, v in tab.items()} == l6.crit.tab
        log("  [crit] (4,6,12) generator table: frontier DP == brute force over 2^21 configurations")
    # --- unit tables vs brute force
    for lat, us in ((lm, [unit_3122_down((0, 0)), unit_3122_up((0, 0))]),
                    (L488(), [unit_488((0, 0)), unit_488_square((0, 0))]),
                    (l6, [unit_4612_A((0, 0)), unit_4612_B((0, 0))])):
        for u in us:
            for which in ("G", "R"):
                k = brute_unit_check(u, lat.nG if which == "G" else lat.nR, which)
            log("  [dp] %s unit %s: frontier DP == brute force (G and R), %d partitions"
                % (lat.name, u.key[0], k))
    # (3,12^2) tile: bridges at 1 must give the kagome tile; random edge order gives same table
    u = unit_3122_tile((0, 0))
    dG = kr.frontier_dp(u.G[0], u.G[1], u.tips, [9, 9, 9])
    eK, cK, tK = kr.tile_graph((0, 0), False)
    dK = kr.frontier_dp(eK, cK, tK, [18])
    tg, tk = kr.TileTable(dG, [9, 9, 9]), kr.TileTable(dK, [18])
    x = Fraction(5, 7)
    vg, dg = tg.eval_exact([x, x, Fraction(1)])
    vk, dk = tk.eval_exact([x])
    mg = {pp: Fraction(v, dg) for pp, v in zip(tg.parts, vg)}
    mk = {pp: Fraction(v, dk) for pp, v in zip(tk.parts, vk)}
    assert all(mg.get(pp, 0) == mk.get(pp, 0) for pp in set(mg) | set(mk))
    idx = list(range(len(u.G[0])))
    random.Random(3).shuffle(idx)
    d2 = kr.frontier_dp([u.G[0][i] for i in idx], [u.G[1][i] for i in idx], u.tips, [9, 9, 9])
    assert d2 == dG
    log("  [dp] (3,12^2) tile (27 edges): bridges at 1 reproduce the kagome tile law exactly at "
        "p=5/7; table invariant under a random edge order (%d partitions)" % len(dG))
    # --- gluing vs edge-level DP on whole regions
    for lat, region in ((L488(), "B2x2"), (l6, "AB"), (lm, "R1")):
        reg = GenRegion(lat, region)
        E, C = [], []
        for uu in reg.units:
            E += uu.G[0]
            C += uu.G[1]
        dp = kr.frontier_dp(E, C, reg.boundary, sizes_of(C, lat.nG))
        x = Fraction(2, 3)
        Pn, Pd = reg.G_exact(x)
        rg = [tuple(rr) for rr in reg.poset.R.tolist()]
        tt = kr.TileTable(dp, sizes_of(C, lat.nG))
        vv, dd = tt.eval_exact([x] * lat.nG)
        m1 = {pp: Fraction(v, dd) for pp, v in zip(tt.parts, vv)}
        m2 = {rg[i]: Fraction(v, Pd) for i, v in enumerate(Pn) if v}
        assert m1 == m2, (lat.name, region)
        log("  [dp] %s region %s: gluing DP == edge-level frontier DP over all %d edges at p=2/3 "
            "(%d partitions)" % (lat.name, region, len(E), len(m1)))
    # --- geometry
    for lat, regions in ((lm, ["D", "R1", "R2", "R3"]), (L488(), ["Q", "B1x1", "B2x2", "B3x2"]),
                         (L488T(), ["Q", "B1x1", "B2x2", "B3x2", "B4x2", "B3x3"]),
                         (l6, ["B", "AB", "F"])):
        for region in regions:
            lattice_checks(lat, region, log)
    for lat, region in ((lm, "R1"), (L488T(), "B2x2"), (l6, "AB"), (L4612S(), "AB")):
        reference_checks(lat, region, log)
    log("  validation done in %.1fs" % (time.time() - t0))


# =================================================================== CLI
def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--lattice", choices=sorted(LATTICES))
    ap.add_argument("--region")
    ap.add_argument("--kinds", default="lower,upper")
    ap.add_argument("--grid", default=None, help="1 free parameter: a:b:step")
    ap.add_argument("--grid2", default=None, help="several free parameters: a:b:st,a:b:st[,...]")
    ap.add_argument("--start", default=None, help="explicit free point(s) 'x[,y]'; ';'-separated")
    ap.add_argument("--refine", type=int, default=0)
    ap.add_argument("--step", type=float, default=None, help="first pattern-search step")
    ap.add_argument("--diag", action="store_true", help="pattern search over all 3^nf-1 moves")
    ap.add_argument("--topk", type=int, default=1, help="pattern search from the k best grid points")
    ap.add_argument("--certify", action="store_true")
    ap.add_argument("--digits", type=int, default=7)
    ap.add_argument("--flow", default="auto", choices=["auto", "python", "c"])
    ap.add_argument("--cbin", default=None)
    ap.add_argument("--validate", action="store_true")
    ap.add_argument("--heavy", action="store_true", help="with --validate: 2^18 brute force")
    ap.add_argument("--out", default=None)
    args = ap.parse_args(argv)
    lines = []

    def log(msg):
        print(msg, flush=True)
        lines.append(msg)
    T0 = time.time()
    log("archimedean_regions.py %s  (python %s, numpy %s)"
        % (" ".join(sys.argv[1:] if argv is None else argv), sys.version.split()[0], np.__version__))
    if args.validate:
        validate(log, heavy=args.heavy)
    if args.lattice:
        lat = LATTICES[args.lattice]()
        reg = GenRegion(lat, args.region)
        log(reg.log)
        reg.poset.check_arcs_refine()
        log("  all %d arcs verified finer->coarser; region digest sha256 %s"
            % (reg.poset.M, reg.digest()[:32]))
        solver, sk = kr.make_solver(reg.poset, args.flow, args.cbin)
        log("  max-flow backend: %s" % sk)
        grids = []
        if args.grid:
            grids = [frange(args.grid)]
        elif args.grid2:
            grids = [frange(g) for g in args.grid2.split(",")]
        elif args.start:
            pass
        out = {}
        for kind in args.kinds.split(","):
            g = grids
            if args.start:
                pts = [tuple(Fraction(x) for x in s.split(",")) for s in args.start.split(";")]
                g = [sorted({pt[i] for pt in pts}) for i in range(len(pts[0]))]
            res = optimise(reg, solver, kind, g, args.refine, log, args.step, args.diag, args.topk)
            good = {k: v for k, v in res.items() if v is not None}
            kb = (max if kind == "lower" else min)(good, key=lambda k: good[k])
            log("  %s best %s: free=%s p=%.9f" % (reg.name, kind, ",".join(kb), good[kb]))
            out[kind] = good[kb]
            if args.certify:
                sc = 10 ** args.digits
                p = Fraction(math.floor(good[kb] * sc), sc) if kind == "lower" else \
                    Fraction(math.ceil(good[kb] * sc), sc)
                for _ in range(3):
                    c = certify(reg, solver, kind, list(kb), p)
                    log("  CERT " + fmt_cert(c))
                    if c["ok"]:
                        break
                    p += Fraction(-1 if kind == "lower" else 1, sc)
        if "lower" in out and "upper" in out:
            log("  %s: %.9f <= p_c <= %.9f   brackets numerical %.7f: %s   published %s"
                % (reg.name, out["lower"], out["upper"], lat.pnum,
                   out["lower"] < lat.pnum < out["upper"], lat.published))
    log("total runtime %.1fs" % (time.time() - T0))
    if args.out:
        with open(args.out, "a", encoding="utf-8") as f:
            f.write("\n".join(lines) + "\n")


if __name__ == "__main__":
    main()
