#!/usr/bin/env python3
"""(4,6,12) bond, UPPER bound: region F with an ARBITRARY core law x on every A-unit (law on the
132 cyclically non-crossing partitions of its 6 tips) and free B-piece laws, against the B-centred
triangular hyperlattice T (Entry 12, Lemma 1).  Spec: notes/entry-draft-4612-T2.md, section 4.

Region F contains THREE cores, all with the same law x (translation invariance of the reference),
so its reference law Q(x) is a homogeneous cubic in x (trilinear form evaluated on the diagonal);
Proposition 2 of Entry 12 (one core => LP) does not apply directly.  Search = sequential LP:
  * J = dQ/dx at x0 (N x 132), by central differences of the multilinear map (error O(eps^2));
  * at fixed p: maximise crit = c.x over x in the simplex and a box |x - x0| <= rho subject to
    the LINEARISED dominations  (Q0 + J (x - x0))(U) <= P_p(U)  for a growing family of up-sets U
    (cutting planes: each new U is a minimum cut of the max-flow/closure problem, Entry 4);
  * the candidate is then checked with the TRUE cubic Q(x) (one propagation + one max-flow);
    violated true cuts are added and the box shrunk.
Nothing of this is used in a proof: the final x is rationalised and certified by the unchanged
exact pipeline (exact crit sign, exact region laws by CRT, integer max-flow verified in Python).
"""
from __future__ import annotations

import argparse
import hashlib
import math
import os
import sys
import time
from fractions import Fraction

import numpy as np
from scipy.optimize import linprog

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import kagome_regions as kr  # noqa: E402
import archimedean_regions as ar  # noqa: E402
import law4612 as lw  # noqa: E402
import lp4612 as lp  # noqa: E402


# =================================================================== region with core laws
def units_of(name):
    if name == "AB":
        return [lw.unit_A((0, 0)), lw.unit_B((0, 0))]
    if name == "ABA":          # test region only (2 cores, does not tile): never certified
        return [lw.unit_A((0, 0)), lw.unit_B((0, 0)), lw.unit_A((0, 1))]
    if name == "F":
        return [lw.unit_A((a, b)) if t == "A" else lw.unit_B((a, b))
                for t, a, b in ar.a_sites_of_face(0, 0)]
    raise KeyError(name)


class CoreRegion(lw.LawRegion):
    def __init__(self, name, glue=None, verbose=False):
        t0 = time.time()
        lat = lw.L4612Law("full")
        self.lat, self.region, self.name = lat, name, "4612core:%s" % name
        self.units = units_of(name)
        self.server, self.gcheb = None, None
        cnt, xy = {}, {}
        for u in self.units:
            xy.update(u.xy)
            for v in u.tips:
                cnt[v] = cnt.get(v, 0) + 1
        assert max(cnt.values()) <= 2
        bnd = [v for v, k in cnt.items() if k == 1]
        cx = sum(xy[v][0] for v in bnd) / len(bnd)
        cy = sum(xy[v][1] for v in bnd) / len(bnd)
        bnd.sort(key=lambda v: math.atan2(xy[v][1] - cy, xy[v][0] - cx))
        self.boundary, self.n = bnd, len(bnd)
        u0 = lw.unit_A((0, 0))
        self.partsA, _ = lp.cyclic_nc_parts(u0.tips, u0.xy)
        self.tA = lp.ATable(self.partsA)
        self.tabG, self.tabR, self.posA = [], [], []
        for k, u in enumerate(self.units):
            dG = kr.frontier_dp(u.G[0], u.G[1], u.tips, [len(u.G[0])])
            if getattr(u, "law", None) is None:           # A-unit: core law
                pa, _ = lp.cyclic_nc_parts(u.tips, u.xy)
                assert pa == self.partsA, "A-unit tip order differs from A(0,0)"
                assert set(dG) <= set(pa)
                for part in pa:
                    dG.setdefault(part, {})
                tG = kr.TileTable(dG, [len(u.G[0])])
                assert tG.parts == self.partsA
                self.tabG.append(tG)
                self.tabR.append(self.tA)
                self.posA.append(k)
            else:
                parts = sorted(set(dG) | set(u.law.parts_realised))
                for part in parts:
                    dG.setdefault(part, {})
                tG = kr.TileTable(dG, [len(u.G[0])])
                self.tabG.append(tG)
                self.tabR.append(lw.LawTable(u.law, tG.parts))
        t1 = time.time()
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
            assert kr.is_noncrossing_fast(r)
        self.final_idx = self.poset.index_of(final)
        self.n_realised = len(final)
        self.crit_sgn = lp.crit_signs(u0.tips, self.partsA)
        self.log = ("%s: n=%d, %d units (%d cores, law on %d cyclic-NC(6) partitions); gluing "
                    "%.1fs; realised %d of NC(%d)=%d; %d covers (%.1fs)"
                    % (self.name, self.n, len(self.units), len(self.posA), len(self.partsA),
                       t2 - t1, len(final), self.n, self.poset.N, self.poset.M, time.time() - t0))

    # crit = c . x  (generator = one A-core + its three pieces)
    crit_vec = lp.LPRegion.crit_vec

    def Q_float(self, x, piece, pos_override=None):
        """Reference law with core law x at every A position (pos_override = {k: vector} replaces
        the core at position k; used for the exact positional Jacobian in the tests)."""
        tv = []
        for k, t in enumerate(self.tabR):
            if k in self.posA:
                tv.append(np.asarray(pos_override[k] if pos_override and k in pos_override else x,
                                     dtype=float))
            else:
                tv.append(t.eval_float(piece))
        return self._prop_float(tv)


def bond_core(reg, h1, h2, b):
    """Core law x of the bond A-unit (h1 square sides, h2 connectors, b bridges), on partsA."""
    u = lw.unit_A((0, 0))
    sizes = lw.kr_sizes(u.R[1])
    d = kr.frontier_dp(u.R[0], u.R[1], u.tips, sizes)
    for part in reg.partsA:
        d.setdefault(part, {})
    t = kr.TileTable(d, sizes)
    assert t.parts == reg.partsA
    return t, t.eval_float([h1, h2, b] + [0.0] * (lw.NCLS - 3))


def jacobian(reg, x0, piece, eps=1e-4, log=None):
    """J[:, k] = d Q / d x_k at x0 (central differences; Q is a cubic polynomial in x, so the
    error is eps^2 * (third-order term), entries <= eps^2)."""
    t0 = time.time()
    n = len(x0)
    J = np.zeros((reg.poset.N, n))
    for k in range(n):
        e = np.zeros(n)
        e[k] = eps
        J[:, k] = (reg.Q_float(x0 + e, piece) - reg.Q_float(x0 - e, piece)) / (2 * eps)
    if log:
        log("  Jacobian %d x %d by central differences (eps=%g): %.1fs" % (J.shape[0], n, eps,
                                                                         time.time() - t0))
    return J


def jacobian_positional(reg, x0, piece):
    """Exact J (sum over positions of the trilinear form with one slot = basis vector)."""
    n = len(x0)
    J = np.zeros((reg.poset.N, n))
    for k in range(n):
        e = np.zeros(n)
        e[k] = 1.0
        for pa in reg.posA:
            J[:, k] += reg.Q_float(x0, piece, {pa: e})
    return J


# =================================================================== sequential LP
class SLP:
    """Linear model Q(x) ~ Q0 + J (x - x0) (centre x0); trust box |x - xc| <= rho around the
    current feasible point xc; cutting planes on up-sets kept across calls (continuation in p)."""
    TOL = 1e-11          # float check tolerance; the certificate is exact

    def __init__(self, reg, solver, piece, x0, J=None, log=print, eps=1e-4):
        self.reg, self.solver, self.piece, self.log = reg, solver, piece, log
        self.c = np.asarray(reg.crit_vec(piece), dtype=float)
        self.eps = eps
        self.set_center(x0, J)
        self.cuts = [np.arange(reg.poset.N) == reg.poset.top]
        self.nflows = 0

    def set_center(self, x0, J=None):
        self.x0 = np.asarray(x0, dtype=float)
        self.xc = self.x0.copy()
        self.Q0 = self.reg.Q_float(self.x0, self.piece)
        self.J = jacobian(self.reg, self.x0, self.piece, self.eps, self.log) if J is None else J
        self._Js = None                     # sparse copy for the flow LP (rebuilt on demand)

    def _mincut(self, w):
        self.nflows += 1
        r = self.solver.solve(kr.float_weights(w, self.reg.poset.bottom))
        mv = r.minval / float(2 ** kr.KFLOAT)
        return (0.0 if mv >= -self.TOL else mv), np.asarray(r.U, dtype=bool)

    def _add(self, U):
        if any(np.array_equal(U, c) for c in self.cuts):
            return False
        self.cuts.append(U)
        return True

    def lp(self, P, rho, margin):
        """max c.x  s.t. linearised dominations on the cuts, simplex, box around xc."""
        A = np.array([self.J[U].sum(axis=0) for U in self.cuts])
        b = np.array([P[U].sum() - self.Q0[U].sum() + self.J[U].sum(axis=0) @ self.x0 - margin
                      for U in self.cuts])
        lo = np.maximum(0.0, self.xc - rho)
        hi = np.minimum(1.0, self.xc + rho)
        res = linprog(-self.c, A_ub=A, b_ub=b, A_eq=np.ones((1, len(self.x0))), b_eq=[1.0],
                      bounds=list(zip(lo, hi)), method="highs")
        if res.status != 0:
            return None
        return np.maximum(res.x, 0.0)

    def at(self, p, rho=0.01, margin=1e-10, max_iter=150):
        """Max crit at p over x in the box with TRUE float domination P_p >=_st Q(x)."""
        P = self.reg.G_float(p)
        for _ in range(max_iter):
            x = self.lp(P, rho, margin)
            if x is None:
                return None, None
            mv, U = self._mincut(P - (self.Q0 + self.J @ (x - self.x0)))
            if mv < 0:
                if not self._add(U):
                    margin *= 10
                    if margin > 1e-6:
                        return None, None
                continue
            mv, U = self._mincut(P - self.reg.Q_float(x, self.piece))
            if mv >= 0:
                return float(self.c @ x), x
            if not self._add(U):
                rho /= 2
                if rho < 1e-6:
                    return None, None
        return None, None


    # ---- direct Strassen flow LP with the linearised core law (preferred; UNTESTED on F)
    def flow_lp(self, P, rho):
        """max c.x  s.t.  Q0 + J (x - x0) + B f = P,  f >= 0 on the cover arcs, sum x = 1,
        |x - xc| <= rho.  For one core (Q linear, J exact) this is exactly lp4612.LP.solve."""
        import scipy.sparse as sps
        if not hasattr(self, "_Bf"):
            N, Mc = self.reg.poset.N, self.reg.poset.M
            lo_ = np.asarray(self.reg.poset.lo, np.int64)
            hi_ = np.asarray(self.reg.poset.hi, np.int64)
            self._Bf = sps.csr_matrix((np.concatenate([-np.ones(Mc), np.ones(Mc)]),
                                       (np.concatenate([lo_, hi_]),
                                        np.concatenate([np.arange(Mc), np.arange(Mc)]))),
                                      shape=(N, Mc))
        if self._Js is None:
            self._Js = sps.csr_matrix(self.J)
        n, Mc = len(self.x0), self.reg.poset.M
        Aeq = sps.vstack([sps.hstack([self._Js, self._Bf]),
                          sps.csr_matrix(np.concatenate([np.ones(n), np.zeros(Mc)]))]).tocsr()
        beq = np.concatenate([P - self.Q0 + self.J @ self.x0, [1.0]])
        lo = np.maximum(0.0, self.xc - rho)
        hi = np.minimum(1.0, self.xc + rho)
        bounds = list(zip(lo, hi)) + [(0, None)] * Mc
        res = linprog(np.concatenate([-self.c, np.zeros(Mc)]), A_eq=Aeq, b_eq=beq,
                      bounds=bounds, method="highs")
        if res.status != 0:
            return None
        return np.maximum(res.x[:n], 0.0)

    def at_flow(self, p, rho=0.01, max_iter=8):
        """Flow LP on the linear model, then the TRUE cubic Q(x) check; on failure shrink rho
        (linearisation error is O(rho^2))."""
        P = self.reg.G_float(p)
        for _ in range(max_iter):
            x = self.flow_lp(P, rho)
            if x is None:
                return None, None
            mv, U = self._mincut(P - self.reg.Q_float(x, self.piece))
            if mv >= 0:
                return float(self.c @ x), x
            rho /= 3
        return None, None


def continuation(slp, p0, step, min_step, log, budget, t_start, rho=0.01, method="cuts"):
    """Decrease p from p0 while max crit > 0 (moving the trust centre to each new optimum).
    method 'cuts' = Kelley cutting planes (SLP.at; correct but slow: on region AB it needs > 150
    max-flows per p from a far start, see entry draft section 4); 'flow' = SLP.at_flow."""
    at = slp.at if method == "cuts" else slp.at_flow
    v, x = at(p0, rho)
    log("  p=%.8f crit*=%s cuts=%d flows=%d (%.0fs)" % (p0, "%+.3e" % v if v is not None else
                                                       "none", len(slp.cuts), slp.nflows,
                                                       time.time() - t_start))
    if v is None or v <= 0:
        return None
    best = (p0, x)
    slp.xc = x
    while step >= min_step and time.time() - t_start < budget:
        p = best[0] - step
        v, x = at(p, rho)
        log("  p=%.8f crit*=%s cuts=%d flows=%d (%.0fs)" % (p, "%+.3e" % v if v is not None
                                                           else "none", len(slp.cuts),
                                                           slp.nflows, time.time() - t_start))
        if v is not None and v > 0:
            best = (p, x)
            slp.xc = x
            step *= 1.5
        else:
            step /= 3
    return best



# =================================================================== certificate
def certify(reg, solver, piece_frac, x, p_frac, K=kr.KEXACT, den=10**12):
    t0 = time.time()
    xs = lp.rationalise(x, den)
    assert all(v >= 0 for v in xs) and sum(xs) == 1
    assert lw.feasible(tuple(Fraction(t) for t in piece_frac))
    cvec = reg.crit_vec(piece_frac, exact=True)
    crit = sum(a * b for a, b in zip(cvec, xs))
    if crit <= 0:
        return {"ok": False, "why": "crit <= 0 after rounding (%.3e)" % float(crit)}
    reg.tA.x = xs
    Pn, Pd = reg.G_exact(p_frac)
    Qn, Qd = reg.R_exact(piece_frac)
    assert sum(Pn) == Pd and sum(Qn) == Qd and min(Pn) >= 0 and min(Qn) >= 0
    nums = [pp * Qd - q * Pd for q, pp in zip(Qn, Pn)]
    dd = Pd * Qd
    W = [(z << K) // dd for z in nums]
    W[reg.poset.bottom] = 1 << (K + 1)
    Wnp = np.array(W, dtype=np.int64)
    assert all(int(a) == b for a, b in zip(Wnp.tolist(), W))
    res = solver.solve(Wnp)
    ok, fh = False, None
    if res.minval >= 0:
        fl = np.asarray(res.flow, dtype=np.int64)
        ok = kr.verify_flow(reg.poset.N, reg.poset.lo, reg.poset.hi, Wnp, fl)
        if ok:
            ok = kr.verify_flow(reg.poset.N, reg.poset.lo, reg.poset.hi, W, [int(z) for z in fl])
        fh = hashlib.sha256(fl.tobytes()).hexdigest()[:16]
    mu = lp.hyperedge_law(reg, xs, piece_frac)
    assert mu["ABC"] - mu["none"] == crit
    xh = hashlib.sha256(repr([str(z) for z in xs]).encode()).hexdigest()[:16]
    return {"ok": ok, "p": p_frac, "crit": crit, "x_sha": xh, "xs": xs, "mu": mu, "flow_sha": fh,
            "W_sha": hashlib.sha256(Wnp.tobytes()).hexdigest()[:16], "minval": res.minval,
            "secs": time.time() - t0}


def fmt_cert(c):
    if not c["ok"] and "why" in c:
        return "FAILED (%s)" % c["why"]
    mu = c["mu"]
    return ("upper bound p* = %s = %.10f  crit = %+.3e (percolates)  mu = (ABC %.6f, AB|C %.6f, "
            "AC|B %.6f, BC|A %.6f, none %.6f)  K=58  %s  (x sha256[:16] %s, flow sha256[:16] %s, "
            "W sha256[:16] %s, %.1fs)"
            % (c["p"], float(c["p"]), float(c["crit"]), float(mu["ABC"]), float(mu["AB|C"]),
               float(mu["AC|B"]), float(mu["BC|A"]), float(mu["none"]),
               "VERIFIED" if c["ok"] else "NOT VERIFIED", c["x_sha"], c["flow_sha"], c["W_sha"],
               c["secs"]))


# =================================================================== validation (local, small)
def validate(log, full=False, method="flow"):
    t0 = time.time()
    # (1) region AB (one core, Q linear): positional Jacobian == central differences, Euler identity
    reg = CoreRegion("AB")
    solver, _ = kr.make_solver(reg.poset, "python")
    pf = (Fraction(0),) * 3 + (Fraction(482399367, 10**9), Fraction(21, 400),
                               Fraction(211447793, 10**9), Fraction(211447793, 10**9))
    piece = tuple(float(v) for v in pf)
    tb, x0 = bond_core(reg, 0.713164, 0.724414, 0.70)
    Jc = jacobian(reg, x0, piece)
    Jp = jacobian_positional(reg, x0, piece)
    assert np.abs(Jc - Jp).max() < 1e-9, np.abs(Jc - Jp).max()
    assert np.abs(Jp @ x0 - reg.Q_float(x0, piece)).max() < 1e-12
    # (2) bond core law == law4612 bond reference law (region AB)
    regL = lw.LawRegion(lw.L4612Law("full"), "AB")
    par = (0.713164, 0.724414, 0.70) + piece[3:]
    assert np.abs(regL.R_float(par) - reg.Q_float(x0, par)).max() < 1e-13
    log("  [AB] bond core law == law4612 bond reference law; J (central diff.) == J (positional)")
    if not full:
        log("  basic validation %.1fs (--validate-full adds the SLP / certificate / ABA tests)"
            % (time.time() - t0))
        return
    # (3) continuation SLP vs the exact LP limit of lp4612 (Strassen flow LP, bisection)
    lpr = lp.LPRegion()
    assert lpr.boundary == reg.boundary and list(lpr.final_idx) == list(reg.final_idx)
    p_lp = lp.bound(lp.LP(lpr), "upper", piece, lo=0.72, hi=0.74, tol=1e-6)
    slp = SLP(reg, solver, piece, x0, J=Jp, log=lambda m: None)
    best = continuation(slp, 0.74, 0.002, 1e-6, lambda m: None, 1e9, time.time(), rho=0.05,
                        method=method)
    log("  [AB] continuation SLP limit %.7f vs flow-LP limit %.7f (%d cuts, %d max-flows)"
        % (best[0], p_lp, len(slp.cuts), slp.nflows))
    assert p_lp - 2e-6 <= best[0] <= p_lp + 3e-4
    # (4) the certificate path (exact laws, rationalised x, integer flow) on AB
    pc = Fraction(math.ceil((best[0] + 5e-7) * 10**7), 10**7)
    slp.xc = best[1]
    v, x = (slp.at if method == "cuts" else slp.at_flow)(float(pc) - 2e-7, 0.05)
    c = certify(reg, solver, pf, x, pc)
    log("  [AB] CERT " + fmt_cert(c))
    assert c["ok"]
    # (5) two-core test region ABA: central-difference J == positional J, Euler J x0 = 2 Q(x0)
    reg2 = CoreRegion("ABA")
    J2c = jacobian(reg2, x0, piece)
    J2p = jacobian_positional(reg2, x0, piece)
    err = np.abs(J2c - J2p).max()
    assert err < 1e-8, err
    assert np.abs(J2p @ x0 - 2 * reg2.Q_float(x0, piece)).max() < 1e-12
    log("  [ABA] 2 cores: central-difference J == positional J (max err %.1e); Euler identity "
        "J x0 = 2 Q(x0)" % err)
    log("  validation %.1fs" % (time.time() - t0))


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--validate", action="store_true")
    ap.add_argument("--validate-full", action="store_true")
    ap.add_argument("--method", default="flow", choices=["flow", "cuts"])
    ap.add_argument("--region", default="F")
    ap.add_argument("--start", default="0.675039,0.724414,0.716691121571",
                    help="bond core (h1,h2,b) for x0")
    ap.add_argument("--piece", default="109709/200000,17633/250000,182643/1000000,185143/1000000",
                    help="alpha,beta,gamma1,gamma2 (exact fractions)")
    ap.add_argument("--hi", type=float, default=0.70898, help="start of the continuation")
    ap.add_argument("--step", type=float, default=1e-5)
    ap.add_argument("--min-step", type=float, default=3e-7)
    ap.add_argument("--rho", type=float, default=0.01, help="trust box half-width")
    ap.add_argument("--budget", type=float, default=1800)
    ap.add_argument("--relin", type=int, default=1, help="re-linearisations after the first pass")
    ap.add_argument("--cbin", default=None)
    ap.add_argument("--cglue", default=None)
    ap.add_argument("--digits", type=int, default=7)
    args = ap.parse_args(argv)

    def log(m):
        print(m, flush=True)
    T0 = time.time()
    log("fcore4612.py %s (python %s, numpy %s)" % (" ".join(sys.argv[1:] if argv is None else argv),
                                                    sys.version.split()[0], np.__version__))
    if args.validate or args.validate_full:
        validate(log, args.validate_full, args.method)
        return
    reg = CoreRegion(args.region, glue=args.cglue, verbose=True)
    log(reg.log)
    if args.cglue:
        t0 = time.time()
        err = reg.enable_gcheb(reg.lat.plo, reg.lat.phi)
        log("  lattice law cached (Chebyshev, search only): %.1fs, err %.1e" % (time.time() - t0,
                                                                               err))
    reg.poset.check_arcs_refine()
    solver, sk = kr.make_solver(reg.poset, "auto", args.cbin)
    reg.tA.x = [0.0] * len(reg.partsA)
    log("  max-flow backend %s; region digest %s" % (sk, reg.digest()[:32]))
    piece_frac = (Fraction(0),) * 3 + tuple(Fraction(s) for s in args.piece.split(","))
    piece = tuple(float(v) for v in piece_frac)
    h1, h2, b = (float(s) for s in args.start.split(","))
    _, x0 = bond_core(reg, h1, h2, b)
    log("  start: bond core (%.6f, %.6f, %.9f), crit(x0) = %.3e" % (h1, h2, b,
                                                                   float(reg.crit_vec(piece) @ x0)))
    slp = SLP(reg, solver, piece, x0, log=log)
    best = continuation(slp, args.hi, args.step, args.min_step, log, args.budget, T0, args.rho,
                        args.method)
    for _ in range(args.relin):
        if best is None or time.time() - T0 > args.budget:
            break
        log("  re-linearising at the best x (p=%.8f)" % best[0])
        slp.set_center(best[1])
        nb = continuation(slp, best[0], args.step, args.min_step, log, args.budget, T0, args.rho,
                          args.method)
        if nb is not None and nb[0] < best[0]:
            best = nb
    if best is None:
        log("  no feasible point")
        return
    log("  best float: p=%.9f" % best[0])
    sc = 10 ** args.digits
    p = Fraction(math.ceil((best[0] + 5e-7) * sc), sc)
    slp.xc = best[1]
    for _ in range(4):
        v, x = (slp.at if args.method == "cuts" else slp.at_flow)(float(p) - 2e-7, args.rho)
        if v is None or v <= 0:
            x = best[1]
        c = certify(reg, solver, piece_frac, x, p)
        log("  CERT " + fmt_cert(c))
        if c["ok"]:
            log("  core law x (den 10^12, order of lp4612.cyclic_nc_parts): %s"
                % ",".join(str(int(v * 10**12)) for v in c["xs"]))
            break
        p += Fraction(1, sc)
    log("total runtime %.1fs" % (time.time() - T0))


if __name__ == "__main__":
    main()
