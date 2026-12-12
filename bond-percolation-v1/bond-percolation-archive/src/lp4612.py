#!/usr/bin/env python3
"""LP-optimal reference laws for the substitution method ((4,6,12) bond, region AB).

Method (new).  In the triangular-hyperlattice reference of law4612.py the A-unit is replaced by an
ARBITRARY random non-crossing partition x of its 6 tips (law x on NC(6), 132 numbers), the
B-pieces by an arbitrary law (alpha, beta, gamma1, gamma2, eps).  For fixed piece law and fixed p:
  * the reference law of region AB is LINEAR in x:  Q = M x;
  * the hyperedge criticality crit = p_ABC - p_empty is LINEAR in x:  crit = c . x;
  * the stochastic order P_p >=_st Q (upper bound) is, by Strassen's theorem on the finite poset
    NC(8), the existence of a nonnegative flow f on the cover arcs (finer -> coarser) with
    M x + (in - out)(f) = P_p.
Hence  "the best reference law for region AB at this p"  is the linear program
    maximise c.x  s.t.  x >= 0, sum x = 1, f >= 0, M x + B f = P_p,
and p is an upper bound for p_c whenever the optimum is > 0 (Bollobas-Riordan Cor. 2.3 +
substitution theorem).  Lower bounds: minimise c.x s.t. P_p + B f = M x, need optimum < 0.
Bisection in p gives the best bound OVER ALL such reference laws (for the given piece law), i.e.
the exact limit of region AB with a B-centred T-hyperlattice reference.  The LP optimum is only a
search device: every claimed bound is re-certified with a rationalised x by the exact pipeline
(exact crit sign, exact region laws, integer max-flow certificate), see --certify.
"""
from __future__ import annotations

import argparse
import hashlib
import itertools
import math
import os
import sys
import time
from fractions import Fraction

import numpy as np
import scipy.sparse as sps
from scipy.optimize import linprog

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import kagome_regions as kr  # noqa: E402
import archimedean_regions as ar  # noqa: E402
import law4612 as lw  # noqa: E402


def cyclic_nc_parts(tips, xy):
    """All partitions of `tips` (RGS in the given tip order) that are non-crossing in the cyclic
    order of the tips around their centroid."""
    cx = sum(xy[v][0] for v in tips) / len(tips)
    cy = sum(xy[v][1] for v in tips) / len(tips)
    order = sorted(range(len(tips)), key=lambda i: math.atan2(xy[tips[i]][1] - cy,
                                                             xy[tips[i]][0] - cx))
    out = []
    for r in kr.nc_rgs(len(tips)):          # r is over cyclic positions
        lab = [0] * len(tips)
        for pos, i in enumerate(order):
            lab[i] = r[pos]
        out.append(kr.canon(tuple(lab)))
    return sorted(set(out)), order


class ATable:
    """Table of an arbitrary A-unit law x over `parts` (TileTable-compatible).  params ignored;
    the law is set with .set(x)."""

    def __init__(self, parts):
        self.parts = list(parts)
        self.sizes = [0] * lw.NCLS
        self.x = None

    def eval_float(self, params):
        return np.asarray([float(v) for v in self.x])

    def eval_exact(self, params):
        xs = [Fraction(v) for v in self.x]
        den = 1
        for v in xs:
            den = den * v.denominator // math.gcd(den, v.denominator)
        return [int(v * den) for v in xs], den

    def digest(self):
        return hashlib.sha256(repr((self.parts, [str(v) for v in self.x])).encode()).hexdigest()


class LPRegion(lw.LawRegion):
    """Region AB with the A-unit reference given by an arbitrary law on cyclic-NC(6)."""

    def __init__(self):
        lat = lw.L4612Law("full")
        uA, uB = lw.unit_A((0, 0)), lw.unit_B((0, 0))
        self.lat, self.region, self.name = lat, "AB", "4612lp:AB"
        self.server, self.gcheb = None, None
        self.units = [uA, uB]
        cnt = {}
        for u in self.units:
            for v in u.tips:
                cnt[v] = cnt.get(v, 0) + 1
        bnd = [v for v, k in cnt.items() if k == 1]
        xy = {}
        for u in self.units:
            xy.update(u.xy)
        cx = sum(xy[v][0] for v in bnd) / len(bnd)
        cy = sum(xy[v][1] for v in bnd) / len(bnd)
        bnd.sort(key=lambda v: math.atan2(xy[v][1] - cy, xy[v][0] - cx))
        self.boundary, self.n = bnd, len(bnd)
        partsA, _ = cyclic_nc_parts(uA.tips, uA.xy)
        dGA = kr.frontier_dp(uA.G[0], uA.G[1], uA.tips, [len(uA.G[0])])
        assert set(dGA) <= set(partsA), "lattice A-unit realises a crossing partition"
        for part in partsA:
            dGA.setdefault(part, {})
        tGA = kr.TileTable(dGA, [len(uA.G[0])])
        assert tGA.parts == partsA
        self.tA = ATable(partsA)
        dGB = kr.frontier_dp(uB.G[0], uB.G[1], uB.tips, [6])
        partsB = sorted(set(dGB) | set(uB.law.parts_realised))
        for part in partsB:
            dGB.setdefault(part, {})
        tGB = kr.TileTable(dGB, [6])
        self.tB = lw.LawTable(uB.law, tGB.parts)
        self.tabG = [tGA, tGB]
        self.tabR = [self.tA, self.tB]
        self.stages, final = kr.glue([tGA.parts, tGB.parts], [uA.tips, uB.tips], self.boundary)
        self.poset = kr.NCPoset(self.n)
        for r in final:
            assert kr.is_noncrossing_fast(r)
        self.final_idx = self.poset.index_of(final)
        self.partsA = partsA
        # crit coefficients per A-partition (generator = A(0,0) + its 3 pieces)
        self.crit_sgn = crit_signs(uA.tips, partsA)
        self.log = ("4612lp:AB: n=%d, A-law over %d cyclic-NC(6) partitions, B pieces %d parts, "
                    "realised %d of NC(8)=%d, %d covers" % (self.n, len(partsA), len(partsB),
                                                            len(final), self.poset.N, self.poset.M))

    def M_matrix(self, piece):
        """Q = M x for the piece law `piece` = full parameter vector (only entries 3..6 used)."""
        bvec = self.tB.eval_float(piece)
        cols = []
        for k in range(len(self.partsA)):
            e = np.zeros(len(self.partsA))
            e[k] = 1.0
            cols.append(kr.Region._propagate_float(self, [e, bvec]))
        return np.array(cols).T

    def crit_vec(self, piece, exact=False):
        pr = lw.piece_probs(piece)
        if exact:
            pr = [Fraction(v) for v in pr]
            out = []
            for row in self.crit_sgn:
                s = Fraction(0)
                for ci, (i, j, k) in enumerate(itertools.product(range(5), repeat=3)):
                    if row[ci]:
                        s += int(row[ci]) * pr[i] * pr[j] * pr[k]
                out.append(s)
            return out
        pr = np.array([float(v) for v in pr])
        cidx = np.array(list(itertools.product(range(5), repeat=3)))
        cw = pr[cidx[:, 0]] * pr[cidx[:, 1]] * pr[cidx[:, 2]]
        return self.crit_sgn @ cw


class ArmTable:
    """Reference law of B0's 'connector part' in region AQ: 6 independent arms (probability
    r = params[3]) from the 6 corners to the centre C (C eliminated): the corners with open arms
    form one block.  TileTable-compatible over a given parts list."""

    def __init__(self, parts):
        self.parts = list(parts)
        self.sizes = [0] * lw.NCLS
        pos = {p: i for i, p in enumerate(self.parts)}
        self.target, self.nopen = [], []
        for m in range(64):
            self.target.append(pos[arm_part(m)])
            self.nopen.append(bin(m).count("1"))
        self.target = np.array(self.target)
        self.nopen = np.array(self.nopen)

    def eval_float(self, params):
        r = float(params[3])
        w = r ** self.nopen * (1 - r) ** (6 - self.nopen)
        return np.bincount(self.target, weights=w, minlength=len(self.parts))

    def eval_exact(self, params):
        r = Fraction(params[3])
        a, d = r.numerator, r.denominator
        out = [0] * len(self.parts)
        for t, k in zip(self.target.tolist(), self.nopen.tolist()):
            out[t] += a ** k * (d - a) ** (6 - k)
        return out, d ** 6

    def digest(self):
        return hashlib.sha256(repr(self.parts).encode()).hexdigest()


def arm_part(m):
    lab, nxt = [], 1
    for k in range(6):
        if m >> k & 1:
            lab.append(0)
        else:
            lab.append(nxt)
            nxt += 1
    return kr.canon(tuple(lab))


def units_AQ(ij):
    """Lattice units of region AQ at Bravais position ij: 'A+' = A-unit + the B-hexagon sides of
    its 3 squares (tips: the 6 bridge ends), and B(ij)'s 3 connector sides (tips: its 6 corners)."""
    uA = lw.unit_A(ij)
    E = list(uA.G[0])
    A = ("A",) + tuple(ij)
    for th, B in ar.a_nbrs(*ij):
        ends = [e[1] for e in ar.double_bridge(A, B, th)]
        E.append(tuple(ends))
    Bs = ("B",) + tuple(ij)
    sides = {frozenset(s) for s in ar.B_SQUARE_SIDES}
    conn = [(ar.h_vert(Bs, k), ar.h_vert(Bs, k + 1)) for k in range(6)
            if frozenset((k, (k + 1) % 6)) not in sides]
    assert len(conn) == 3
    tipsB = [ar.h_vert(Bs, k) for k in range(6)]
    uAp = ar.Unit(("A+", ij), uA.tips, (E, [0] * len(E)), None, uA.xy)
    uC = ar.Unit(("Cn", ij), tipsB, (conn, [0] * 3), None, {v: ar.h_xy(v) for v in tipsB})
    return uAp, uC


def check_AQ_tiling(R=3):
    """AQ translates are edge-disjoint, their union is the union of the AB translates (the
    (4,6,12) edges) on the window, and the vertices the central translate shares with other
    translates are exactly its boundary."""
    own, vown, ref = {}, {}, set()
    for a in range(-R, R + 1):
        for b in range(-R, R + 1):
            for u in units_AQ((a, b)):
                for e in u.G[0]:
                    fe = frozenset(e)
                    assert fe not in own, "AQ translates overlap"
                    own[fe] = (a, b)
                    for w in e:
                        vown.setdefault(w, set()).add((a, b))
    for a in range(-R - 1, R + 2):
        for b in range(-R - 1, R + 2):
            for u in (ar.unit_4612_A((a, b)), ar.unit_4612_B((a, b))):
                for e in u.G[0]:
                    ref.add((frozenset(e), (a, b)))
    big = {e for e, _ in ref}
    inner = {e for e, (a, b) in ref if max(abs(a), abs(b)) <= R - 1}
    assert set(own) <= big and inner <= set(own), "AQ edges != (4,6,12) edges on the window"
    cen = set()
    for u in units_AQ((0, 0)):
        for e in u.G[0]:
            cen |= set(e)
    shared = {w for w in cen if len(vown[w]) > 1}
    cnt = {}
    for u in units_AQ((0, 0)):
        for v in u.tips:
            cnt[v] = cnt.get(v, 0) + 1
    bnd = {v for v, k in cnt.items() if k == 1}
    assert shared == bnd, (len(shared), len(bnd))
    return len(bnd)


class AQRegion(LPRegion):
    """Region AQ with an arbitrary core law x (A-unit + its 3 square sides on the B-hexagons: any
    law on cyclic-NC(6) of its tips) and arms r to the B-centres.  Generator = core + 6 arms."""

    def __init__(self):
        lat = lw.L4612Law("full")
        self.lat, self.region, self.name = lat, "AQ", "4612lp:AQ"
        self.server, self.gcheb = None, None
        uAp, uC = units_AQ((0, 0))
        self.units = [uAp, uC]
        cnt = {}
        for u in self.units:
            for v in u.tips:
                cnt[v] = cnt.get(v, 0) + 1
        bnd = [v for v, k in cnt.items() if k == 1]
        xy = {}
        for u in self.units:
            xy.update(u.xy)
        cx = sum(xy[v][0] for v in bnd) / len(bnd)
        cy = sum(xy[v][1] for v in bnd) / len(bnd)
        bnd.sort(key=lambda v: math.atan2(xy[v][1] - cy, xy[v][0] - cx))
        self.boundary, self.n = bnd, len(bnd)
        partsA, _ = cyclic_nc_parts(uAp.tips, uAp.xy)
        dGA = kr.frontier_dp(uAp.G[0], uAp.G[1], uAp.tips, [len(uAp.G[0])])
        assert set(dGA) <= set(partsA)
        for part in partsA:
            dGA.setdefault(part, {})
        tGA = kr.TileTable(dGA, [len(uAp.G[0])])
        self.tA = ATable(partsA)
        dGC = kr.frontier_dp(uC.G[0], uC.G[1], uC.tips, [3])
        partsC = sorted(set(dGC) | {arm_part(m) for m in range(64)})
        for part in partsC:
            dGC.setdefault(part, {})
        tGC = kr.TileTable(dGC, [3])
        self.tB = ArmTable(tGC.parts)
        self.tabG = [tGA, tGC]
        self.tabR = [self.tA, self.tB]
        self.stages, final = kr.glue([tGA.parts, tGC.parts], [uAp.tips, uC.tips], self.boundary)
        self.poset = kr.NCPoset(self.n)
        for r in final:
            assert kr.is_noncrossing_fast(r)
        self.final_idx = self.poset.index_of(final)
        self.partsA = partsA
        tips = uAp.tips
        cent = [[k for k, (th, B) in enumerate(ar.a_nbrs(0, 0)) if v[1] == B][0] for v in tips]
        self.arm_coef = np.zeros((len(partsA), 7), dtype=np.int64)   # by number of open arms
        for pi, part in enumerate(partsA):
            for m in range(64):
                par = list(range(9))

                def fd(x):
                    while par[x] != x:
                        x = par[x]
                    return x
                for i in range(6):
                    for j in range(i):
                        if part[i] == part[j]:
                            ra, rb = fd(i), fd(j)
                            if ra != rb:
                                par[rb] = ra
                for i in range(6):
                    if m >> i & 1:
                        ra, rb = fd(i), fd(6 + cent[i])
                        if ra != rb:
                            par[rb] = ra
                t = [fd(6), fd(7), fd(8)]
                k = bin(m).count("1")
                if t[0] == t[1] == t[2]:
                    self.arm_coef[pi, k] += 1
                elif len(set(t)) == 3:
                    self.arm_coef[pi, k] -= 1
        self.log = ("4612lp:AQ: n=%d, core law over %d cyclic-NC(6) partitions, realised %d of "
                    "NC(8)=%d, %d covers" % (self.n, len(partsA), len(final), self.poset.N,
                                             self.poset.M))

    def crit_vec(self, piece, exact=False):
        r = Fraction(piece[3]) if exact else float(piece[3])
        w = [r ** k * (1 - r) ** (6 - k) for k in range(7)]
        if exact:
            return [sum(int(c) * wk for c, wk in zip(row, w)) for row in self.arm_coef]
        return self.arm_coef @ np.array(w)


class PairRegion:
    """Region AB with the most general admissible reference for the pair of decompositions
    (regions AB, generators = A-sites): the 'own' cell = A-core xi_a together with its piece
    eta_{a,beta(a)} on the B-hexagon of its own region (beta(a) = B at 90 deg) may be ARBITRARILY
    correlated; its law y is any law on partitions of the 7 points (6 A-tips, C_beta(a)) that are
    non-crossing in the cyclic order 'A-tips around A with C inserted between the two tips on
    beta(a)'.  The other two pieces of each generator keep the independent law eta.  Cells of the
    common refinement of the two decompositions are independent, so regions are independent and
    generators are i.i.d. (see notes, Lemma 1').  Lattice law: from an LPRegion (same boundary)."""

    def __init__(self):
        self.name = "4612lp:AB-pair"
        self.lat_reg = LPRegion()
        L = self.lat_reg
        self.poset, self.boundary, self.n = L.poset, L.boundary, L.n
        uA = lw.unit_A((0, 0))
        B0 = ("B", 0, 0)
        C0 = ("cB", 0, 0)
        tips = list(uA.tips)
        own = [i for i, v in enumerate(tips) if v[1] == B0]
        assert len(own) == 2
        # the own cell only touches the region boundary at the 4 A-tips not on beta(a) and at C:
        # its law is a law on partitions of these 5 points (the 2 own tips are internal).
        _, order = cyclic_nc_parts(tips, uA.xy)
        keep = [i for i in order if i not in own]           # cyclic order of the other 4 tips
        first_own = min(order.index(i) for i in own)
        if sorted(order.index(i) for i in own) == [0, 5]:
            first_own = 6
        cyc_full = [i for i in order[:first_own] if i not in own] + ["C"] +             [i for i in order[first_own:] if i not in own]
        ptsl = [tips[i] for i in keep] + [C0]
        idx = {i: k for k, i in enumerate(keep)}
        idx["C"] = 4
        cyc = [idx[i] for i in cyc_full]
        pts = ptsl
        tips_other = [tips[i] for i in keep]
        parts = set()
        for r in kr.nc_rgs(5):
            lab = [0] * 5
            for k, i in enumerate(cyc):
                lab[i] = r[k]
            parts.add(kr.canon(tuple(lab)))
        self.partsA = sorted(parts)
        self.tA = ATable(self.partsA)
        # other two pieces of B0: sides (0,1) and (2,3), u1 = first corner, plus C0
        oth = [s for s in ar.B_SQUARE_SIDES if s != (4, 5)]
        assert ar.B_SQUARE_SIDES[0] == (4, 5)
        corners = [ar.h_vert(B0, k) for k in range(4)]
        tipsO = corners + [C0]
        self.combo_O = {}
        for combo in itertools.product(range(5), repeat=2):
            par = list(range(5))

            def fd(z):
                while par[z] != z:
                    z = par[z]
                return z
            for (a, b), o in zip(oth, combo):
                loc = (a, b, 4)
                for i, j in lw.PIECE_LINKS[o]:
                    ra, rb = fd(loc[i]), fd(loc[j])
                    if ra != rb:
                        par[rb] = ra
            self.combo_O[combo] = kr.canon(tuple(fd(k) for k in range(5)))
        self.partsO = sorted(set(self.combo_O.values()))
        self.stages, final = kr.glue([self.partsA, self.partsO], [pts, tipsO], self.boundary)
        for r in final:
            assert kr.is_noncrossing_fast(r), "realised partition is crossing"
        self.final_idx = self.poset.index_of(final)
        # crit coefficients: pair partition + independent pieces on the other two B's
        groups = []
        for th, B in ar.a_nbrs(0, 0):
            if B == B0:
                continue
            ends = [i for i, v in enumerate(tips) if v[1] == B]
            ks = {tips[i][2]: i for i in ends}
            side = [s_ for s_ in ar.B_SQUARE_SIDES if set(s_) == set(ks)][0]
            groups.append((ks[side[0]], ks[side[1]], B))
        pmap = {i: k for k, i in enumerate(keep)}
        self.combos2 = list(itertools.product(range(5), repeat=2))
        self.sgn = np.zeros((len(self.partsA), 25), dtype=np.int64)
        for pi, part in enumerate(self.partsA):
            for ci, combo in enumerate(self.combos2):
                par = list(range(7))        # 0..3 other tips, 4 = C0 (terminal), 5, 6 others

                def fd(z):
                    while par[z] != z:
                        z = par[z]
                    return z
                for i in range(5):
                    for j in range(i):
                        if part[i] == part[j]:
                            ra, rb = fd(i), fd(j)
                            if ra != rb:
                                par[rb] = ra
                for g, ((i1, i2, B), o) in enumerate(zip(groups, combo)):
                    loc = (pmap[i1], pmap[i2], 5 + g)
                    for a, b in lw.PIECE_LINKS[o]:
                        ra, rb = fd(loc[a]), fd(loc[b])
                        if ra != rb:
                            par[rb] = ra
                t = [fd(4), fd(5), fd(6)]
                if t[0] == t[1] == t[2]:
                    self.sgn[pi, ci] = 1
                elif len(set(t)) == 3:
                    self.sgn[pi, ci] = -1
        self.log = ("4612lp:AB-pair: n=%d, own-cell law over %d NC(5) partitions, other pieces %d "
                    "parts, realised %d of NC(8)=%d" % (self.n, len(self.partsA), len(self.partsO),
                                                        len(final), self.poset.N))

    def _ovec(self, piece, exact=False):
        pr = lw.piece_probs(piece)
        if exact:
            pr = [Fraction(t) for t in pr]
            den = 1
            for t in pr:
                den = den * t.denominator // math.gcd(den, t.denominator)
            num = [int(t * den) for t in pr]
            pos = {p: i for i, p in enumerate(self.partsO)}
            out = [0] * len(self.partsO)
            for (i, j), part in self.combo_O.items():
                out[pos[part]] += num[i] * num[j]
            return out, den ** 2
        pr = [float(t) for t in pr]
        pos = {p: i for i, p in enumerate(self.partsO)}
        out = np.zeros(len(self.partsO))
        for (i, j), part in self.combo_O.items():
            out[pos[part]] += pr[i] * pr[j]
        return out

    def _prop(self, v0, v1):
        v = np.asarray(v0, float)
        for (A, Tt, O, nout) in self.stages:
            v = np.bincount(O, weights=v[A] * np.asarray(v1)[Tt], minlength=nout)
        out = np.zeros(self.poset.N)
        out[self.final_idx] = v
        return out

    def M_matrix(self, piece):
        ov = self._ovec(piece)
        cols = []
        for k in range(len(self.partsA)):
            e = np.zeros(len(self.partsA))
            e[k] = 1.0
            cols.append(self._prop(e, ov))
        return np.array(cols).T

    def crit_vec(self, piece, exact=False):
        pr = lw.piece_probs(piece)
        if exact:
            pr = [Fraction(t) for t in pr]
            return [sum(int(row[ci]) * pr[i] * pr[j] for ci, (i, j) in enumerate(self.combos2)
                        if row[ci]) for row in self.sgn]
        pr = np.array([float(t) for t in pr])
        cw = np.array([pr[i] * pr[j] for i, j in self.combos2])
        return self.sgn @ cw

    def G_float(self, p):
        return self.lat_reg.G_float(p)

    def G_exact(self, p):
        return self.lat_reg.G_exact(p)

    def R_exact(self, piece):
        xn, xd = self.tA.eval_exact(piece)
        on, od = self._ovec(piece, exact=True)
        v = xn
        for (A, Tt, O, nout) in self.stages:
            new = [0] * nout
            for a, t, o in zip(A.tolist(), Tt.tolist(), O.tolist()):
                new[o] += v[a] * on[t]
            v = new
        out = [0] * self.poset.N
        for i, z in zip(self.final_idx.tolist(), v):
            out[i] = z
        return out, xd * od


def crit_signs(tips, parts):
    groups = []
    for th, B in ar.a_nbrs(0, 0):
        ends = [i for i, v in enumerate(tips) if v[1] == B]
        ks = {tips[i][2]: i for i in ends}
        side = [s for s in ar.B_SQUARE_SIDES if set(s) == set(ks)][0]
        groups.append((ks[side[0]], ks[side[1]]))
    combos = list(itertools.product(range(5), repeat=3))
    sgn = np.zeros((len(parts), len(combos)), dtype=np.int64)
    for pi, part in enumerate(parts):
        for ci, combo in enumerate(combos):
            par = list(range(9))

            def fd(x):
                while par[x] != x:
                    x = par[x]
                return x
            for i in range(6):
                for j in range(i):
                    if part[i] == part[j]:
                        ra, rb = fd(i), fd(j)
                        if ra != rb:
                            par[rb] = ra
            for g, ((i1, i2), o) in enumerate(zip(groups, combo)):
                loc = (i1, i2, 6 + g)
                for a, b in lw.PIECE_LINKS[o]:
                    ra, rb = fd(loc[a]), fd(loc[b])
                    if ra != rb:
                        par[rb] = ra
            t = [fd(6), fd(7), fd(8)]
            if t[0] == t[1] == t[2]:
                sgn[pi, ci] = 1
            elif len(set(t)) == 3:
                sgn[pi, ci] = -1
    return sgn


class LP:
    def __init__(self, reg):
        self.reg = reg
        N, Mc = reg.poset.N, reg.poset.M
        lo = np.asarray(reg.poset.lo, np.int64)
        hi = np.asarray(reg.poset.hi, np.int64)
        # B f: flow on arc lo->hi leaves lo, enters hi
        rows = np.concatenate([lo, hi])
        cols = np.concatenate([np.arange(Mc), np.arange(Mc)])
        vals = np.concatenate([-np.ones(Mc), np.ones(Mc)])
        self.Bf = sps.csr_matrix((vals, (rows, cols)), shape=(N, Mc))
        self.N, self.Mc = N, Mc

    def solve(self, kind, p, piece, eta=0.0, pshift=0.0):
        """Optimal crit over A-laws x.  upper: max c.x s.t. M x + B f = P_{p - pshift};
        lower: min c.x s.t. P_{p + pshift} + B f = M x.  Returns (crit_opt, x) or (None, None)."""
        reg = self.reg
        M = reg.M_matrix(piece)
        c = reg.crit_vec(piece)
        nA = M.shape[1]
        if kind == "upper":
            P = reg.G_float(p - pshift)
            Aeq = sps.hstack([sps.csr_matrix(M), self.Bf])
            obj = np.concatenate([-c, np.zeros(self.Mc)])
        else:
            P = reg.G_float(p + pshift)
            Aeq = sps.hstack([sps.csr_matrix(-M), self.Bf])
            P = -P
            obj = np.concatenate([c, np.zeros(self.Mc)])
        ones = sps.csr_matrix(np.concatenate([np.ones(nA), np.zeros(self.Mc)]))
        Aeq = sps.vstack([Aeq, ones]).tocsr()
        beq = np.concatenate([P, [1.0]])
        # bottom row is implied (sum of rows) -> keep all; HiGHS handles redundancy
        res = linprog(obj, A_eq=Aeq, b_eq=beq, bounds=(0, None), method="highs")
        if res.status != 0:
            return None, None
        x = res.x[:nA]
        val = float(c @ x)
        return val, x


def bound(lp, kind, piece, lo=0.60, hi=0.80, tol=1e-7):
    """Bisection: upper -> smallest p with max crit > 0; lower -> largest p with min crit < 0."""
    def good(p):
        v, _ = lp.solve(kind, p, piece)
        return v is not None and ((v > 0) if kind == "upper" else (v < 0))
    a, b = lo, hi
    if kind == "upper":
        if not good(b):
            return None
        while b - a > tol:
            m = (a + b) / 2
            a, b = (a, m) if good(m) else (m, b)
        return b
    if not good(a):
        return None
    while b - a > tol:
        m = (a + b) / 2
        a, b = (m, b) if good(m) else (a, m)
    return a


def rationalise(x, den=10**9):
    xs = [Fraction(max(0, round(v * den)), den) for v in x]
    k = max(range(len(xs)), key=lambda i: xs[i])
    xs[k] += 1 - sum(xs)
    assert xs[k] >= 0 and sum(xs) == 1
    return xs


def hyperedge_law(reg, xs, piece):
    """Exact law of the hyperedge partition h_a on {A,B,C} (region AB / law pieces):
    returns dict {'ABC', 'AB|C', 'AC|B', 'BC|A', 'none'} -> Fraction."""
    tips = lw.unit_A((0, 0)).tips
    groups = []
    for th, B in ar.a_nbrs(0, 0):
        ends = [i for i, v in enumerate(tips) if v[1] == B]
        ks = {tips[i][2]: i for i in ends}
        side = [s_ for s_ in ar.B_SQUARE_SIDES if set(s_) == set(ks)][0]
        groups.append((ks[side[0]], ks[side[1]]))
    pr = [Fraction(t) for t in lw.piece_probs(piece)]
    out = {"ABC": Fraction(0), "AB|C": Fraction(0), "AC|B": Fraction(0), "BC|A": Fraction(0),
           "none": Fraction(0)}
    for part, xp in zip(reg.partsA, xs):
        if not xp:
            continue
        for combo in itertools.product(range(5), repeat=3):
            w = pr[combo[0]] * pr[combo[1]] * pr[combo[2]]
            if not w:
                continue
            par = list(range(9))

            def fd(z):
                while par[z] != z:
                    z = par[z]
                return z
            for i in range(6):
                for j in range(i):
                    if part[i] == part[j]:
                        ra, rb = fd(i), fd(j)
                        if ra != rb:
                            par[rb] = ra
            for g, ((i1, i2), o) in enumerate(zip(groups, combo)):
                loc = (i1, i2, 6 + g)
                for a, b in lw.PIECE_LINKS[o]:
                    ra, rb = fd(loc[a]), fd(loc[b])
                    if ra != rb:
                        par[rb] = ra
            A, B, C = fd(6), fd(7), fd(8)
            key = ("ABC" if A == B == C else "AB|C" if A == B else "AC|B" if A == C
                   else "BC|A" if B == C else "none")
            out[key] += xp * w
    assert sum(out.values()) == 1
    return out


def certify(lp, kind, piece_frac, p_frac, pshift=2e-7, K=kr.KEXACT, solver=None):
    """LP at p_frac with a safety shift, rationalise x, then the exact pipeline."""
    reg = lp.reg
    v, x = lp.solve(kind, float(p_frac), [float(t) for t in piece_frac], pshift=pshift)
    if v is None:
        return {"ok": False, "why": "LP infeasible"}
    xs = rationalise(x)
    assert lw.feasible(tuple(Fraction(t) for t in piece_frac)), "piece law is not a probability vector"
    cvec = reg.crit_vec(piece_frac, exact=True)
    crit = sum(a * b for a, b in zip(cvec, xs))
    if (crit <= 0) if kind == "upper" else (crit >= 0):
        return {"ok": False, "why": "crit sign after rounding %s" % float(crit)}
    reg.tA.x = xs
    t0 = time.time()
    Pn, Pd = reg.G_exact(p_frac)
    Qn, Qd = reg.R_exact(piece_frac)
    assert sum(Pn) == Pd and sum(Qn) == Qd and min(Pn) >= 0 and min(Qn) >= 0
    den = Pd * Qd
    if kind == "lower":
        nums = [q * Pd - pp * Qd for q, pp in zip(Qn, Pn)]
    else:
        nums = [pp * Qd - q * Pd for q, pp in zip(Qn, Pn)]
    W = [(z << K) // den for z in nums]
    W[reg.poset.bottom] = 1 << (K + 1)
    Wnp = np.array(W, dtype=np.int64)
    res = solver.solve(Wnp)
    ok, fh = False, None
    if res.minval >= 0:
        fl = np.asarray(res.flow, dtype=np.int64)
        ok = kr.verify_flow(reg.poset.N, reg.poset.lo, reg.poset.hi, Wnp, fl) and \
            kr.verify_flow(reg.poset.N, reg.poset.lo, reg.poset.hi, W, [int(z) for z in fl])
        fh = hashlib.sha256(fl.tobytes()).hexdigest()[:16]
    xh = hashlib.sha256(repr([str(z) for z in xs]).encode()).hexdigest()[:16]
    mu = hyperedge_law(reg, xs, piece_frac) if reg.name == "4612lp:AB" else None
    if mu is not None:
        assert mu["ABC"] - mu["none"] == crit, "hyperedge law inconsistent with crit"
    return {"ok": ok, "kind": kind, "p": p_frac, "crit": crit, "x": xs, "x_sha": xh, "mu": mu,
            "minval": res.minval, "flow_sha": fh, "secs": time.time() - t0, "piece": piece_frac}


def validate(log):
    """The LP objects agree with the bond-graph pipeline when x is the A-unit's bond law:
    exact crit (c.x == CritLaw) and exact region law (M x == LawRegion reference law)."""
    reg = LPRegion()
    lat = lw.L4612Law("graph")
    base = lw.LawRegion(lat, "AB")
    assert base.boundary == reg.boundary
    h1, h2, b, r, y = (Fraction(7, 10), Fraction(3, 4), Fraction(2, 3), Fraction(5, 7),
                       Fraction(1, 9))
    params = (h1, h2, b) + tuple(lw.graph_piece(r, y))
    uA = lw.unit_A((0, 0))
    tabA = kr.frontier_dp(uA.R[0], uA.R[1], uA.tips, lw.kr_sizes(uA.R[1]))
    tt = kr.TileTable(tabA, lw.kr_sizes(uA.R[1]))
    nums, den = tt.eval_exact(list(params))
    xmap = {p: Fraction(v, den) for p, v in zip(tt.parts, nums)}
    x = [xmap.get(p, Fraction(0)) for p in reg.partsA]
    assert sum(x) == 1
    cv = reg.crit_vec(params, exact=True)
    assert sum(a * c for a, c in zip(x, cv)) == lat.crit(params)
    reg.tA.x = x
    q1, d1 = reg.R_exact(params)
    q2, d2 = base.R_exact(params)
    assert all(Fraction(a, d1) == Fraction(c, d2) for a, c in zip(q1, q2))
    log("  [lp] with x = the bond law of the A-unit: c.x == crit and M x == reference region law "
        "(exact, %d partitions)" % reg.poset.N)


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--kinds", default="upper")
    ap.add_argument("--piece", default="graph:0.69634716,0",
                    help="'graph:r,y' or 'law:alpha,beta,gamma1,gamma2'; ';'-separated starts")
    ap.add_argument("--search", type=int, default=0, help="pattern-search rounds over the piece law")
    ap.add_argument("--step", type=float, default=0.04)
    ap.add_argument("--budget", type=float, default=1e9)
    ap.add_argument("--certify", action="store_true")
    ap.add_argument("--digits", type=int, default=7)
    ap.add_argument("--cbin", default=None)
    ap.add_argument("--xout", default=None, help="write the certified A-law (exact) to this file")
    args = ap.parse_args(argv)

    def log(m):
        print(m, flush=True)
    T0 = time.time()
    log("lp4612.py %s (python %s, numpy %s)" % (" ".join(sys.argv[1:] if argv is None else argv),
                                                 sys.version.split()[0], np.__version__))
    validate(log)
    reg = LPRegion()
    log(reg.log)
    reg.poset.check_arcs_refine()
    lp = LP(reg)
    solver, sk = kr.make_solver(reg.poset, "auto", args.cbin)
    log("  max-flow backend %s" % sk)

    def piece_of(spec):
        kindp, vals = spec.split(":")
        v = [float(t) for t in vals.split(",")]
        if kindp == "graph":
            return list(lw.graph_piece(v[0], v[1]))
        return v

    for kind in args.kinds.split(","):
        best = None
        for spec in args.piece.split(";"):
            law = piece_of(spec)
            t0 = time.time()
            pb = bound(lp, kind, [0, 0, 0] + law)
            log("  %s piece %s -> p = %s (%.1fs)" % (kind, ",".join("%.6f" % t for t in law),
                                                   pb, time.time() - t0))
            st = args.step
            cur = (law, pb)
            for _ in range(args.search):
                while time.time() - T0 < args.budget:
                    nb = cur
                    for i in range(4):
                        for sg in (-1, 1):
                            l2 = list(cur[0])
                            l2[i] = round(l2[i] + sg * st, 9)
                            if min(l2) < 0 or sum(l2) > 1:
                                continue
                            q = bound(lp, kind, [0, 0, 0] + l2)
                            if q is None:
                                continue
                            if nb[1] is None or (q < nb[1] if kind == "upper" else q > nb[1]):
                                nb = (l2, q)
                    if nb is cur:
                        break
                    cur = nb
                    log("    -> %s p=%.7f" % (",".join("%.6f" % t for t in cur[0]), cur[1]))
                st /= 4
            if cur[1] is not None and (best is None or
                                       (cur[1] < best[1] if kind == "upper" else cur[1] > best[1])):
                best = cur
        log("  %s best: piece %s p=%.7f" % (kind, ",".join("%.9f" % t for t in best[0]), best[1]))
        if args.certify:
            sc = 10 ** args.digits
            law = [Fraction(round(t * 10**9), 10**9) for t in best[0]]
            piece = [Fraction(0)] * 3 + law
            p = Fraction(math.ceil(best[1] * sc), sc) if kind == "upper" else \
                Fraction(math.floor(best[1] * sc), sc)
            for _ in range(6):
                c = certify(lp, kind, piece, p, solver=solver)
                if c.get("ok"):
                    log("  CERT %s bound p* = %s = %.10f  piece law %s; A-law x sha256[:16] %s; "
                        "crit = %+.3e; K=58 VERIFIED (flow sha256[:16] %s, %.1fs)"
                        % (kind, c["p"], float(c["p"]), ",".join(str(t) for t in law),
                           c["x_sha"], float(c["crit"]), c["flow_sha"], c["secs"]))
                    if c.get("mu"):
                        log("    hyperedge law on {A,B,C}: " + ", ".join(
                            "%s %.6e" % (k, float(v)) for k, v in c["mu"].items()))
                    if args.xout:
                        with open(args.xout, "a") as f:
                            f.write("# %s p*=%s piece=%s\n" % (kind, c["p"], ",".join(map(str, law))))
                            for part, z in zip(reg.partsA, c["x"]):
                                if z:
                                    f.write("%s %s\n" % ("".join(map(str, part)), z))
                    break
                log("  CERT attempt at p = %s failed (%s)" % (p, c.get("why", "flow min %s" % c.get("minval"))))
                p += Fraction(1 if kind == "upper" else -1, sc)
    log("total runtime %.1fs" % (time.time() - T0))


if __name__ == "__main__":
    main()
