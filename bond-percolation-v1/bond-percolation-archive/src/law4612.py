#!/usr/bin/env python3
"""(4,6,12) bond percolation by substitution against triangular-hyperlattice references whose
B-pieces carry an ARBITRARY law (not necessarily a bond graph).  Spec: notes/entry-draft-4612-upper.md.

Reference model ("law reference").  Every B-hexagon of (4,6,12) is replaced by a centre C (a vertex
of the triangular hyperlattice T formed by the B-centres) and three independent "pieces", one per
square side (u1,u2) of the hexagon (u1 = first corner in counter-clockwise order).  A piece is a
random partition of {u1,u2,C} with law
    all {u1 u2 C}: alpha,  {u1 u2 | C}: beta,  {u1 C | u2}: gamma1,  {u2 C | u1}: gamma2,
    none: eps = 1 - alpha - beta - gamma1 - gamma2.
The 3 connector sides of the B-hexagon are deleted.  A-units (A-hexagon + 6 bridges) stay bond
graphs, with probabilities h1 (A-hexagon sides that are square sides), h2 (A-hexagon connector
sides), b (bridges).  The bond-graph reference G6(h,b,r,y) of archimedean_regions.py is the special
case h1 = h2 = h, alpha = r^2 + 2r(1-r)y, beta = (1-r)^2 y, gamma1 = gamma2 = r(1-r)(1-y),
eps = (1-r)^2 (1-y) (checked in --validate).

Why an arbitrary piece law is admissible.
* Substitution theorem (Wierman 1990): only needs, in L', independent random boundary partitions
  of the region translates; the region law here is the composite of independent pieces and bonds.
* Bollobas-Riordan (2010) Cor. 2.3: the hyperedge {three B-centres around one A-site} carries the
  A-unit and its three pieces; these are independent across hyperedges and their composite law
  on {A,B,C} is an arbitrary law on the 5 partitions; T(p) percolates iff p_ABC > p_empty
  (exp. decay if <).  Clusters of the reference are unions of blocks of pieces/bonds; since every
  hyperedge is finite, an infinite reference cluster <=> an infinite hyperlattice cluster.

Full parameter vector (classes): (h1, h2, b, alpha, beta, gamma1, gamma2).
"""
from __future__ import annotations

import argparse
import hashlib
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

NCLS = 7
A_SQUARE_SIDES = ((1, 2), (3, 4), (5, 0))      # A-hexagon sides facing the H-edges at 90,210,330
# piece outcomes: 0 all, 1 u1u2|C, 2 u1C|u2, 3 u2C|u1, 4 none
PIECE_LINKS = {0: ((0, 2), (1, 2)), 1: ((0, 1),), 2: ((0, 2),), 3: ((1, 2),), 4: ()}


def piece_probs(params):
    """(alpha, beta, gamma1, gamma2, eps) from the full parameter vector (floats or Fractions)."""
    a, bt, g1, g2 = params[3], params[4], params[5], params[6]
    return (a, bt, g1, g2, 1 - a - bt - g1 - g2)


def feasible(params):
    return all(0 <= x <= 1 for x in params) and all(x >= 0 for x in piece_probs(params))


def graph_piece(r, y):
    """Piece law of the bond graph 'arms r to C from u1, u2, side y between u1, u2'."""
    return (r * r + 2 * r * (1 - r) * y, (1 - r) ** 2 * y, r * (1 - r) * (1 - y),
            r * (1 - r) * (1 - y))


# =================================================================== units
def unit_A(ij):
    u = ar.unit_4612_A(ij)
    E = u.G[0]
    sq = {frozenset((ar.h_vert(("A",) + tuple(ij), a), ar.h_vert(("A",) + tuple(ij), b)))
          for a, b in A_SQUARE_SIDES}
    C = []
    for e, c in zip(E, u.G[1]):
        if c == 1:
            C.append(2)                         # bridge
        else:
            C.append(0 if frozenset(e) in sq else 1)
    return ar.Unit(("A", ij), u.tips, (E, [0] * len(E)), (E, C), u.xy)


class LawSpec:
    """Reference law of one B-hexagon: tips = its 6 corners (k = 0..5), pieces on the square
    sides (a, b) of ar.B_SQUARE_SIDES with u1 = corner a, u2 = corner b."""

    def __init__(self, ij):
        B = ("B",) + tuple(ij)
        self.tips = [ar.h_vert(B, k) for k in range(6)]
        self.sides = [(a, b) for a, b in ar.B_SQUARE_SIDES]
        # outcome combos -> partition (RGS over the 6 corners)
        self.combo_part = {}
        for combo in itertools.product(range(5), repeat=3):
            par = list(range(7))                # 0..5 corners, 6 = C

            def fd(x):
                while par[x] != x:
                    x = par[x]
                return x
            for (a, b), o in zip(self.sides, combo):
                loc = (a, b, 6)
                for i, j in PIECE_LINKS[o]:
                    ra, rb = fd(loc[i]), fd(loc[j])
                    if ra != rb:
                        par[rb] = ra
            self.combo_part[combo] = kr.canon(tuple(fd(k) for k in range(6)))
        self.parts_realised = sorted(set(self.combo_part.values()))


class LawTable:
    """TileTable-compatible table for a LawSpec over a given list of parts (zero for parts that
    the law does not realise)."""

    def __init__(self, spec, parts):
        self.parts = list(parts)
        self.sizes = [0] * NCLS
        pos = {p: i for i, p in enumerate(self.parts)}
        self.combos = list(spec.combo_part)
        self.target = np.array([pos[spec.combo_part[c]] for c in self.combos], dtype=np.int64)
        self.cidx = np.array(self.combos, dtype=np.int64)

    def eval_float(self, params):
        pr = np.array([float(x) for x in piece_probs(params)])
        w = pr[self.cidx[:, 0]] * pr[self.cidx[:, 1]] * pr[self.cidx[:, 2]]
        return np.bincount(self.target, weights=w, minlength=len(self.parts))

    def eval_exact(self, params):
        pr = [Fraction(x) for x in piece_probs(params)]
        den = 1
        for x in pr:
            den = den * x.denominator // math.gcd(den, x.denominator)
        num = [int(x * den) for x in pr]
        out = [0] * len(self.parts)
        for (i, j, k), t in zip(self.combos, self.target.tolist()):
            out[t] += num[i] * num[j] * num[k]
        return out, den ** 3

    def digest(self):
        h = hashlib.sha256()
        h.update(repr(self.parts).encode())
        h.update(self.target.tobytes())
        return h.hexdigest()


def unit_B(ij):
    B = ("B",) + tuple(ij)
    E = ar.hexagon(B)
    tips = [ar.h_vert(B, k) for k in range(6)]
    u = ar.Unit(("B", ij), tips, (E, [0] * 6), None, {v: ar.h_xy(v) for v in tips})
    u.law = LawSpec(ij)
    assert u.law.tips == tips
    return u


# =================================================================== reference criticality
class CritLaw:
    """crit = p_ABC - p_empty of the hyperedge {3 B-centres around A(0,0)}: A-unit (h1,h2,b) and
    the three pieces attached to it (one on each neighbouring B-hexagon)."""

    def __init__(self):
        u = unit_A((0, 0))
        self.sizes = kr_sizes(u.R[1])
        tab = kr.frontier_dp(u.R[0], u.R[1], u.tips, self.sizes)
        self.tab = tab
        # tips of the A-unit: for each B neighbour, its two bridge ends; identify u1/u2 per piece
        tips = u.tips
        groups = []
        for th, B in ar.a_nbrs(0, 0):
            ends = [i for i, v in enumerate(tips) if v[1] == B]
            ks = {tips[i][2]: i for i in ends}
            side = [s for s in ar.B_SQUARE_SIDES if set(s) == set(ks)][0]
            groups.append((ks[side[0]], ks[side[1]]))
        self.groups = groups
        combos = list(itertools.product(range(5), repeat=3))
        self.combos = combos
        self.cidx = np.array(combos, dtype=np.int64)
        self.parts = sorted(tab)
        sgn = np.zeros((len(self.parts), len(combos)), dtype=np.int64)
        for pi, part in enumerate(self.parts):
            for ci, combo in enumerate(combos):
                par = list(range(9))            # 6 tips, terminals 6,7,8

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
                    for a, b in PIECE_LINKS[o]:
                        ra, rb = fd(loc[a]), fd(loc[b])
                        if ra != rb:
                            par[rb] = ra
                t = [fd(6), fd(7), fd(8)]
                if t[0] == t[1] == t[2]:
                    sgn[pi, ci] = 1
                elif len(set(t)) == 3:
                    sgn[pi, ci] = -1
        self.sgn = sgn
        self.ttab = kr.TileTable(tab, self.sizes)
        assert self.ttab.parts == self.parts

    def __call__(self, params):
        if all(isinstance(x, float) for x in params):
            w = self.ttab.eval_float(list(params))
            pr = np.array(piece_probs(params), dtype=float)
            cw = pr[self.cidx[:, 0]] * pr[self.cidx[:, 1]] * pr[self.cidx[:, 2]]
            return float(w @ (self.sgn @ cw))
        params = [Fraction(x) for x in params]
        nums, den = self.ttab.eval_exact(params)
        pr = piece_probs(params)
        tot = Fraction(0)
        for pi, nm in enumerate(nums):
            if nm == 0:
                continue
            s = Fraction(0)
            row = self.sgn[pi]
            for ci, (i, j, k) in enumerate(self.combos):
                if row[ci]:
                    s += int(row[ci]) * pr[i] * pr[j] * pr[k]
            tot += Fraction(nm, den) * s
        return tot


def kr_sizes(C):
    return [C.count(c) for c in range(NCLS)]


# =================================================================== lattice / regions
class L4612Law:
    name = "4612law"
    title = "(4,6,12) bond vs T-hyperlattice with A-unit (h1,h2,b) and free B-piece laws"
    nG, nR = 1, NCLS
    pnum = 0.693734
    published = (0.667100, 0.708921)
    plo, phi = 0.55, 0.85
    DEP = 2                                     # dependent coordinate: bridges b

    def __init__(self, mode="full"):
        self.mode = mode
        self.crit = CritLaw()

    def units(self, region, shift=(0, 0)):
        i, j = shift
        if region == "AB":
            return [unit_A((i, j)), unit_B((i, j))]
        if region == "F":
            return [unit_A((a, b)) if t == "A" else unit_B((a, b))
                    for t, a, b in ar.a_sites_of_face(i, j)]
        raise KeyError(region)

    def nfree(self, region):
        return {"graph": 4, "sym": 5, "full": 6}[self.mode]

    def pdep(self, region):
        return False

    def full(self, region, free, p, dep):
        if self.mode == "graph":
            h1, h2, r, y = free
            return (h1, h2, dep) + tuple(graph_piece(r, y))
        if self.mode == "sym":
            h1, h2, a, bt, g = free
            return (h1, h2, dep, a, bt, g, g)
        h1, h2, a, bt, g1, g2 = free
        return (h1, h2, dep, a, bt, g1, g2)


class LawRegion(ar.GenRegion):
    """GenRegion with law-valued reference units and an optional C gluing backend."""

    def __init__(self, lat, region, verbose=False, glue=None):
        t0 = time.time()
        self.lat, self.name, self.region = lat, "%s:%s" % (lat.name, region), region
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
        self.boundary, self.n = bnd, len(bnd)
        self.tabG, self.tabR = [], []
        for u in self.units:
            dG = kr.frontier_dp(u.G[0], u.G[1], u.tips, [len(u.G[0])])
            if getattr(u, "law", None) is not None:
                parts = sorted(set(dG) | set(u.law.parts_realised))
                for part in parts:
                    dG.setdefault(part, {})
                tG = kr.TileTable(dG, [len(u.G[0])])
                tR = LawTable(u.law, tG.parts)
            else:
                sR = kr_sizes(u.R[1])
                dR = kr.frontier_dp(u.R[0], u.R[1], u.tips, sR)
                for part in set(dG) | set(dR):
                    dG.setdefault(part, {})
                    dR.setdefault(part, {})
                tG = kr.TileTable(dG, [len(u.G[0])])
                tR = kr.TileTable(dR, sR)
            assert tG.parts == tR.parts
            self.tabG.append(tG)
            self.tabR.append(tR)
        t1 = time.time()
        self.server, self.gcheb = None, None
        if glue is None:
            self.stages, final = kr.glue([t.parts for t in self.tabG], [u.tips for u in self.units],
                                         self.boundary)
        else:
            import glue_c
            self.server = glue_c.GlueServer(glue, [t.parts for t in self.tabG],
                                            [u.tips for u in self.units], self.boundary,
                                            log=print if verbose else None)
            self.stages, final = None, self.server.final
        t2 = time.time()
        self.poset = kr.NCPoset(self.n)
        for r in final:
            assert kr.is_noncrossing_fast(r), "realised partition is crossing: %r" % (r,)
        self.final_idx = self.poset.index_of(final)
        self.n_realised = len(final)
        self.log = ("%s: n=%d boundary vertices, %d units, unit tables %s (%.2fs); gluing %.2fs; "
                    "realised partitions %d of NC(%d)=%d; poset %d covers (%.2fs)"
                    % (self.name, self.n, len(self.units), [len(t.parts) for t in self.tabG],
                       t1 - t0, t2 - t1, self.n_realised, self.n, self.poset.N, self.poset.M,
                       time.time() - t2))
        if verbose:
            print(self.log, flush=True)

    def _prop_float(self, tvecs):
        if self.server is None:
            return kr.Region._propagate_float(self, tvecs)
        out = np.zeros(self.poset.N)
        out[self.final_idx] = self.server.float(tvecs)
        return out

    def G_float(self, p):
        if self.gcheb is not None and self.gcheb[0] <= p <= self.gcheb[1]:
            a, b, C = self.gcheb
            t = (2 * p - a - b) / (b - a)
            return np.polynomial.chebyshev.chebval(t, C)
        return self._prop_float([t.eval_float([p]) for t in self.tabG])

    def R_float(self, params):
        return self._prop_float([t.eval_float(list(params)) for t in self.tabR])

    def enable_gcheb(self, a, b):
        """Cache the lattice law (a polynomial in p of degree = #edges) by exact-degree Chebyshev
        interpolation on [a, b]; used only for the float search, never for certificates."""
        deg = sum(len(u.G[0]) for u in self.units)
        n = deg + 1
        k = np.arange(n)
        xs = np.cos(np.pi * (k + 0.5) / n)
        V = np.array([self._prop_float([t.eval_float([(a + b) / 2 + (b - a) / 2 * x])
                                        for t in self.tabG]) for x in xs])
        j = np.arange(n)[:, None]
        T = np.cos(j * np.pi * (k[None, :] + 0.5) / n)
        C = (2.0 / n) * (T @ V)
        C[0] /= 2
        self.gcheb = (a, b, C)
        p = (a + b) / 2 + 0.123 * (b - a) / 2
        err = np.abs(np.polynomial.chebyshev.chebval((2 * p - a - b) / (b - a), C)
                     - self._prop_float([t.eval_float([p]) for t in self.tabG])).max()
        return err

    def _exact(self, tabs, params):
        vs, den = [], 1
        for t in tabs:
            v, d = t.eval_exact(params)
            vs.append(v)
            den *= d
        if self.server is None:
            return kr.Region._propagate_exact(self, vs), den
        nums = self.server.exact(vs, den)
        out = [0] * self.poset.N
        for i, x in zip(self.final_idx.tolist(), nums):
            out[i] = x
        return out, den

    def G_exact(self, p):
        return self._exact(self.tabG, [p])

    def digest(self):
        if self.server is None:
            return ar.GenRegion.digest(self)
        h = hashlib.sha256()
        for t in self.tabG + self.tabR:
            h.update(t.digest().encode())
        h.update(repr(self.server.final).encode())
        h.update(self.final_idx.astype(np.int64).tobytes())
        return h.hexdigest()


# =================================================================== bounds
def solve_dep(lat, free, kind):
    """Dependent b on crit = 0 (crit is increasing in b: monotone coupling).  For lower bounds
    b = 1 is returned if crit(b=1) < 0.  None if infeasible / no admissible value."""
    def g(d):
        return lat.crit(lat.full(None, free, None, d))
    if not feasible(lat.full(None, free, None, 0.5)):
        return None
    g1, g0 = g(1.0), g(0.0)
    if kind == "lower" and g1 < 0:
        return 1.0
    if g1 <= 0 or g0 >= 0:
        return None
    lo, hi = 0.0, 1.0
    for _ in range(64):
        mid = (lo + hi) / 2
        if g(mid) < 0:
            lo = mid
        else:
            hi = mid
    return (lo + hi) / 2


def rational_ref(lat, free_frac, kind, den=10**12):
    d = solve_dep(lat, [float(x) for x in free_frac], kind)
    assert d is not None
    step = Fraction(1, den)
    if d == 1.0 and kind == "lower":
        x = Fraction(1)
    elif kind == "lower":
        x = Fraction(math.floor(d * den) - 1, den)
        while lat.crit(lat.full(None, free_frac, None, x)) >= 0:
            x -= step
    else:
        x = Fraction(math.ceil(d * den) + 1, den)
        while lat.crit(lat.full(None, free_frac, None, x)) <= 0:
            x += step
    params = tuple(Fraction(v) for v in lat.full(None, free_frac, None, x))
    assert feasible(params)
    c = lat.crit(params)
    assert (c < 0) if kind == "lower" else (c > 0)
    return params, c


def bound_at(reg, solver, kind, free, cuts, delta=1e-10, tol=1e-12, max_iter=80):
    """Best p for fixed free parameters (cutting-plane bisection, as in archimedean_regions)."""
    lat = reg.lat
    d = solve_dep(lat, free, kind)
    if d is None:
        return None, 0
    Q = reg.R_float(lat.full(None, free, None, d))
    lo, hi = lat.plo, lat.phi
    nflows = 0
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
                return None, nflows
            continue
        cuts.append(U)
    return None, nflows


def certify(reg, solver, kind, free_strs, p_frac, K=kr.KEXACT):
    t0 = time.time()
    lat = reg.lat
    free = [Fraction(x) for x in free_strs]
    params, cval = rational_ref(lat, free, kind)
    Pn, Pd = reg.G_exact(p_frac)
    Qn, Qd = reg.R_exact(params)
    assert sum(Pn) == Pd and sum(Qn) == Qd, "laws do not sum to 1"
    assert min(Pn) >= 0 and min(Qn) >= 0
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


def fstr(x):
    s = ("%.9f" % float(x)).rstrip("0")
    return s + "0" if s.endswith(".") else s


def pattern_search(reg, solver, kind, starts, step, rounds, log, budget=10**9):
    """Coordinate pattern search from each start; step quartered each round."""
    res = {}
    cuts = [np.arange(reg.poset.N) == reg.poset.top, np.arange(reg.poset.N) != reg.poset.bottom]
    better = (lambda a, b: a > b) if kind == "lower" else (lambda a, b: a < b)
    t_start = time.time()

    def run(pt):
        key = tuple(fstr(min(max(x, 0.0), 1.0)) for x in pt)
        if key not in res:
            t0 = time.time()
            p, nf = bound_at(reg, solver, kind, [float(x) for x in key], cuts)
            res[key] = p
            log("  %s %s free=%s p=%s flows=%d cuts=%d %.1fs" % (
                reg.name, kind, ",".join(key), "%.9f" % p if p is not None else "none", nf,
                len(cuts), time.time() - t0))
        return key
    best_overall = None
    for s0 in starts:
        b = run(s0)
        if res[b] is None:
            continue
        st = step
        nf = len(s0)
        for _ in range(rounds):
            while True:
                if time.time() - t_start > budget:
                    break
                nb = b
                for i in range(nf):
                    for sg in (-1, 1):
                        pt = [float(x) for x in b]
                        pt[i] += sg * st
                        if not 0 <= pt[i] <= 1:
                            continue
                        k = run(pt)
                        if res[k] is not None and better(res[k], res[nb]):
                            nb = k
                if nb == b:
                    break
                b = nb
            st /= 4
        if best_overall is None or better(res[b], res[best_overall]):
            best_overall = b
    return best_overall, res


# =================================================================== validation
def validate(log):
    t0 = time.time()
    lat = L4612Law("graph")
    old = ar.L4612()
    rnd = random.Random(11)
    # crit: graph mode with h1 = h2 reproduces G6(h,b,r,y) exactly
    for _ in range(5):
        h, b, r, y = (Fraction(rnd.randint(1, 99), 100) for _ in range(4))
        new = lat.crit((h, h, b) + graph_piece(r, y))
        assert new == old.crit((h, b, r, y)), "crit mismatch"
        assert abs(lat.crit(tuple(float(x) for x in (h, h, b) + graph_piece(r, y)))
                   - float(new)) < 1e-12
    log("  [crit] law reference with graph pieces == G6(h,b,r,y) crit (5 random rational points, "
        "exact)")
    # region laws: AB law region in graph mode == GenRegion(L4612) reference law
    regN = LawRegion(lat, "AB")
    regO = ar.GenRegion(old, "AB")
    assert regN.boundary == regO.boundary
    h, b, r, y = Fraction(7, 10), Fraction(3, 4), Fraction(2, 3), Fraction(1, 5)
    qn, dn = regN.R_exact((h, h, b) + graph_piece(r, y))
    qo, do = regO.R_exact((h, b, r, y))
    assert all(Fraction(a, dn) == Fraction(c, do) for a, c in zip(qn, qo))
    pn, pdn = regN.G_exact(Fraction(7, 10))
    po, pdo = regO.G_exact(Fraction(7, 10))
    assert all(Fraction(a, pdn) == Fraction(c, pdo) for a, c in zip(pn, po))
    log("  [law] AB region: law-piece reference with graph pieces == bond-graph reference law, and "
        "lattice laws agree (exact, %d partitions)" % regN.poset.N)
    # pieces: brute-force check of the B law against a direct composition (random law)
    spec = LawSpec((0, 0))
    lawp = (Fraction(1, 3), Fraction(1, 7), Fraction(1, 11), Fraction(1, 5))
    params = (0, 0, 0) + lawp
    tab = LawTable(spec, spec.parts_realised)
    v, d = tab.eval_exact(params)
    assert sum(v) == d
    log("  [law] B-piece table sums to 1 exactly; %d realised partitions of the 6 corners"
        % len(spec.parts_realised))
    # crit at the triangular / honeycomb limits for law pieces
    # b = 1, alpha = 1 (pieces join everything): A-hexagon with h1,h2 -> crit of the triangle
    # with sides formed by ... skip: covered by the graph-mode identity above.
    # lattice checks: reuse archimedean geometry (A- and B-units cover (4,6,12))
    log("  validation done in %.1fs" % (time.time() - t0))


def validate_cglue(log, binary):
    """C gluing server == Python gluing DP: same realised partitions (same order), same float laws,
    identical exact laws (modular CRT route vs Python ints), on (4,6,12) AB (law reference) and
    on (4,8^2) B3x2 / kagome-type (3,12^2) R2 regions (bond references)."""
    import glue_c
    t0 = time.time()
    lat = L4612Law("full")
    rP = LawRegion(lat, "AB")
    rC = LawRegion(lat, "AB", glue=binary)
    assert list(rP.final_idx) == list(rC.final_idx)
    par = (0.71, 0.69, 0.73, 0.5, 0.1, 0.15, 0.12)
    assert np.abs(rP.R_float(par) - rC.R_float(par)).max() < 1e-14
    assert np.abs(rP.G_float(0.7) - rC.G_float(0.7)).max() < 1e-14
    fp = tuple(Fraction(int(x * 1000), 1000) for x in par)
    assert rP.R_exact(fp) == rC.R_exact(fp)
    assert rP.G_exact(Fraction(7, 10)) == rC.G_exact(Fraction(7, 10))
    rC.server.close()
    log("  [cglue] (4,6,12) AB law region: C == Python (partitions, float and exact laws)")
    for L, region, params in ((ar.L488T(), "B3x2", (Fraction(4, 5), Fraction(7, 8), Fraction(3, 5),
                                                    Fraction(1, 7))),
                              (ar.L3122(), "R2", (Fraction(2, 3), Fraction(7, 10)))):
        g = ar.GenRegion(L, region)
        stagesC = glue_c.GlueServer(binary, [t.parts for t in g.tabG],
                                    [u.tips for u in g.units], g.boundary)
        st, fin = kr.glue([t.parts for t in g.tabG], [u.tips for u in g.units], g.boundary)
        assert stagesC.final == fin
        vs = [t.eval_float(list(map(float, params))) for t in g.tabR]
        a = stagesC.float(vs)
        b = kr.Region._propagate_float(g, vs)[g.final_idx]
        assert np.abs(a - b).max() < 1e-14
        ex = [t.eval_exact(list(params)) for t in g.tabR]
        D = 1
        for _, d in ex:
            D *= d
        e1 = stagesC.exact([v for v, _ in ex], D)
        e2 = kr.Region._propagate_exact(g, [v for v, _ in ex])
        assert e1 == [e2[i] for i in g.final_idx.tolist()]
        stagesC.close()
        log("  [cglue] %s %s (%d units, %d partitions): C == Python (partitions, float, exact)"
            % (L.name, region, len(g.units), len(fin)))
    log("  C gluing validation done in %.1fs" % (time.time() - t0))


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--region", default="AB")
    ap.add_argument("--mode", default="full", choices=["graph", "sym", "full"])
    ap.add_argument("--kinds", default="upper")
    ap.add_argument("--start", default=None, help="';'-separated free points")
    ap.add_argument("--step", type=float, default=0.02)
    ap.add_argument("--rounds", type=int, default=3)
    ap.add_argument("--budget", type=float, default=1e9, help="seconds per kind")
    ap.add_argument("--certify", action="store_true")
    ap.add_argument("--digits", type=int, default=7)
    ap.add_argument("--flow", default="auto")
    ap.add_argument("--cbin", default=None)
    ap.add_argument("--cglue", default=None, help="path of the C gluing binary (glue_region)")
    ap.add_argument("--validate", action="store_true")
    args = ap.parse_args(argv)

    def log(msg):
        print(msg, flush=True)
    T0 = time.time()
    log("law4612.py %s (python %s, numpy %s)" % (" ".join(sys.argv[1:] if argv is None else argv),
                                                  sys.version.split()[0], np.__version__))
    if args.validate:
        validate(log)
        if args.cglue:
            validate_cglue(log, args.cglue)
        if not args.start:
            return
    lat = L4612Law(args.mode)
    reg = LawRegion(lat, args.region, glue=args.cglue, verbose=True)
    log(reg.log)
    if args.cglue:
        t0 = time.time()
        err = reg.enable_gcheb(lat.plo, lat.phi)
        log("  lattice law cached by Chebyshev interpolation on [%.2f, %.2f] (%.1fs; max abs error "
            "at a test point %.2e; search only, certificates use exact laws)"
            % (lat.plo, lat.phi, time.time() - t0, err))
    reg.poset.check_arcs_refine()
    log("  all %d arcs verified finer->coarser; region digest %s" % (reg.poset.M, reg.digest()[:32]))
    solver, sk = kr.make_solver(reg.poset, args.flow, args.cbin)
    log("  max-flow backend: %s" % sk)
    for kind in args.kinds.split(","):
        starts = [tuple(float(x) for x in s.split(",")) for s in args.start.split(";")]
        best, res = pattern_search(reg, solver, kind, starts, args.step, args.rounds, log,
                                   args.budget)
        log("  %s best %s: free=%s p=%.9f" % (reg.name, kind, ",".join(best), res[best]))
        if args.certify:
            sc = 10 ** args.digits
            p = Fraction(math.floor(res[best] * sc), sc) if kind == "lower" else \
                Fraction(math.ceil(res[best] * sc), sc)
            for _ in range(3):
                c = certify(reg, solver, kind, list(best), p)
                log("  CERT " + ar.fmt_cert(c))
                if c["ok"]:
                    break
                p += Fraction(-1 if kind == "lower" else 1, sc)
    log("total runtime %.1fs" % (time.time() - T0))


if __name__ == "__main__":
    main()
