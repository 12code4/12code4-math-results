#!/usr/bin/env python3
"""(4,6,12) bond UPPER bound: region F (or AB) with an ARBITRARY A-core law x (law on the 132
cyclically non-crossing partitions of the 6 A-tips, the same x in every core) and a fixed B-piece
law, against the B-centred triangular hyperlattice T (Lemma 1 / Prop. 3 of
notes/entry-draft-4612-upper.md and notes/entry-draft-4612-T2.md).  Machine-3 rewrite of the search
of fcore4612.py, for a machine without scipy and with a 600 MB memory cap:

  * gluing / adjoint / max-flow in ONE low-memory C process (fcore_engine_m3.c, bit-packed stage
    maps; region F ~0.35 GB);
  * search = trust-region Kelley cutting planes in (p, x) with an INCUMBENT: every iterate is
    checked with the TRUE cubic Q(x) by an exact-structure max-flow, and only true-feasible points
    are ever kept (the 2026-10-17 Jules run of fcore4612 --method cuts returned "no feasible point"
    because pure Kelley iterates are infeasible until convergence; it did not show infeasibility);
    the cut gradients are exact (reverse-mode adjoint of the gluing map), the master LP is solved
    by a small dense Mehrotra interior-point method written here;
  * the certificate is the unchanged exact pipeline: rationalised x (den 10^12, sum exactly 1,
    entries >= 0), exact crit sign, exact region laws (residues mod 62-bit primes + CRT, re-checked
    to sum to the denominator), W = floor(2^58 w), integer max-flow re-verified in Python ints.

Floats are search only.  Usage: see main() / --help.
"""
from __future__ import annotations

import argparse
import hashlib
import json
import math
import os
import subprocess
import sys
import tempfile
import time
from array import array
from fractions import Fraction

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import scipy_stub_m3  # noqa: E402
scipy_stub_m3.install()
import kagome_regions as kr  # noqa: E402
import archimedean_regions as ar  # noqa: E402
import law4612 as lw  # noqa: E402
import lp4612 as lp  # noqa: E402
import glue_c  # noqa: E402  (PRIMES, CRT conventions)


# =================================================================== light NC poset
class LightNCPoset(kr.NCPoset):
    """kr.NCPoset with the cover computation in small chunks (same arcs, same order)."""
    CH = 1 << 16

    def _covers(self):
        n = self.n
        X, A, B = array("i"), array("b"), array("b")
        rng = range(n)
        from itertools import combinations
        for xi, r in enumerate(self.R.tolist()):
            lastpos, first = {}, {}
            prev = [0] * n
            for i in rng:
                l = r[i]
                if l in lastpos:
                    prev[i] = lastpos[l]
                else:
                    first[l] = i
                lastpos[l] = i
            for l, f in first.items():
                prev[f] = lastpos[l]
            seen = [False] * n
            for i0 in rng:
                if seen[i0]:
                    continue
                labs = []
                i = i0
                while not seen[i]:
                    seen[i] = True
                    labs.append(r[i])
                    i = prev[(i + 1) % n]
                if len(labs) > 1:
                    labs.sort()
                    for a, b in combinations(labs, 2):
                        X.append(xi)
                        A.append(a)
                        B.append(b)
        X = np.frombuffer(X, dtype=np.int32)
        A = np.frombuffer(A, dtype=np.int8)[:, None]
        B = np.frombuffer(B, dtype=np.int8)[:, None]
        Y = np.empty(len(X), dtype=np.int32)
        w = (np.int64(1) << (4 * np.arange(n, dtype=np.int64)))
        CH = self.CH
        for s in range(0, len(X), CH):
            Rx = self.R[X[s:s + CH]]
            a, b = A[s:s + CH], B[s:s + CH]
            Rm = np.where(Rx == b, a, Rx)
            Rm = np.where(Rm > b, Rm - 1, Rm).astype(np.int64)
            c = (Rm * w).sum(axis=1)
            idx = np.searchsorted(self.codes, c)
            assert np.all(self.codes[idx] == c), "merge left NC(n)"
            Y[s:s + CH] = idx
        return X.astype(np.int32), Y

    def check_arcs_refine(self):
        n = self.n
        first = np.zeros_like(self.R)
        for i in range(n):
            eq = self.R[:, :i + 1] == self.R[:, i:i + 1]
            first[:, i] = np.argmax(eq, axis=1)
        for s in range(0, self.M, self.CH):
            lo = self.lo[s:s + self.CH]
            hi = self.hi[s:s + self.CH]
            Ry = self.R[hi]
            Fx = first[lo].astype(np.int64)
            ok = np.take_along_axis(Ry, Fx, axis=1) == Ry
            assert ok.all(), "arc not a refinement"
            assert np.all(self.R[lo].max(axis=1) == self.R[hi].max(axis=1) + 1)
        return True


# =================================================================== engine client
class Engine:
    def __init__(self, binary, tiles_parts, tiles_tips, boundary, log=None):
        self.dir = tempfile.mkdtemp(prefix="fcm3_")
        ids = {}
        for tips in tiles_tips:
            for v in tips:
                ids.setdefault(v, len(ids))
        spec = os.path.join(self.dir, "spec.bin")
        with open(spec, "wb") as f:
            np.array([len(tiles_tips)], np.int64).tofile(f)
            for parts, tips in zip(tiles_parts, tiles_tips):
                np.array([len(tips)], np.int64).tofile(f)
                np.array([ids[v] for v in tips], np.int64).tofile(f)
                np.array([len(parts)], np.int64).tofile(f)
                np.array(parts, np.uint8).reshape(len(parts), len(tips)).tofile(f)
            np.array([len(boundary)], np.int64).tofile(f)
            np.array([ids[v] for v in boundary], np.int64).tofile(f)
        fin = os.path.join(self.dir, "final.bin")
        self.proc = subprocess.Popen([binary, spec, fin], stdin=subprocess.PIPE,
                                     stdout=subprocess.PIPE, stderr=subprocess.PIPE)
        msgs = []
        while True:
            line = self.proc.stderr.readline().decode()
            if not line:
                raise RuntimeError("engine failed: %s" % "".join(msgs))
            msgs.append(line)
            if log:
                log("    " + line.rstrip())
            if "built" in line:
                break
        self.build_log = "".join(msgs)
        with open(fin, "rb") as f:
            nlive = int(np.fromfile(f, np.int64, 1)[0])
            live = np.fromfile(f, np.int64, nlive).tolist()
            ns = int(np.fromfile(f, np.int64, 1)[0])
            S = np.fromfile(f, np.uint8, ns * nlive).reshape(ns, nlive)
        inv = {i: v for v, i in ids.items()}
        live = [inv[i] for i in live]
        perm = [live.index(b) for b in boundary]
        self.final = [kr.canon(tuple(int(r[k]) for k in perm)) for r in S.tolist()]
        assert len(set(self.final)) == len(self.final)
        self.nparts = [len(p) for p in tiles_parts]
        self.nfinal = ns
        self.N = None

    def _send(self, arr):
        self.proc.stdin.write(np.ascontiguousarray(arr).tobytes())

    def _read(self, n, dt):
        b = self.proc.stdout.read(n * np.dtype(dt).itemsize)
        if len(b) != n * np.dtype(dt).itemsize:
            raise RuntimeError("engine died: " + self.proc.stderr.read().decode()[-2000:])
        return np.frombuffer(b, dt).copy()

    def set_poset(self, lo, hi, N):
        self._send(np.array([5, N, len(lo)], np.int64))
        self._send(np.asarray(lo, np.int32))
        self._send(np.asarray(hi, np.int32))
        self.proc.stdin.flush()
        assert int(self._read(1, np.int64)[0]) == 0
        self.N, self.M = N, len(lo)

    def float(self, tvecs):
        self._send(np.array([1], np.int64))
        for t, n in zip(tvecs, self.nparts):
            t = np.asarray(t, np.float64)
            assert len(t) == n
            self._send(t)
        self.proc.stdin.flush()
        return self._read(self.nfinal, np.float64)

    def adjoint(self, g):
        self._send(np.array([3], np.int64))
        self._send(np.asarray(g, np.float64))
        self.proc.stdin.flush()
        return [self._read(n, np.float64) for n in self.nparts]

    def mod(self, q, tres):
        self._send(np.array([2], np.int64))
        self._send(np.array([q], np.uint64))
        for t, n in zip(tres, self.nparts):
            assert len(t) == n
            self._send(np.array(t, np.uint64))
        self.proc.stdin.flush()
        return self._read(self.nfinal, np.uint64)

    def mincut(self, W, want_flow=False):
        W = np.asarray(W, np.int64)
        assert len(W) == self.N
        self._send(np.array([4, 1 if want_flow else 0], np.int64))
        self._send(W)
        self.proc.stdin.flush()
        hdr = self._read(2, np.int64)
        side = self._read(self.N, np.uint8).astype(bool)
        fl = self._read(self.M, np.int64) if want_flow else None
        return kr.FlowResult(int(hdr[0]) - int(hdr[1]), fl, side)

    def exact(self, tnums, D):
        """Exact final numerators over D (CRT as glue_c.GlueServer.exact)."""
        need, m, ps = D + 1, 1, []
        for q in glue_c.PRIMES:
            if m > need:
                break
            ps.append(q)
            m *= q
        assert m > need, "not enough primes"
        x = [0] * self.nfinal
        M = 1
        for q in ps:
            res = self.mod(q, [[int(v) % q for v in t] for t in tnums]).tolist()
            inv = pow(M % q, -1, q)
            x = [xi + M * (((r - xi % q) * inv) % q) for xi, r in zip(x, res)]
            M *= q
        assert sum(x) == D, "CRT reconstruction does not sum to D"
        assert min(x) >= 0 and max(x) <= D
        return x

    def close(self):
        try:
            self._send(np.array([0], np.int64))
            self.proc.stdin.close()
            self.proc.wait(timeout=10)
        except Exception:
            self.proc.kill()


class FlowAdapter:
    """kr-solver-compatible wrapper (solve(W) -> FlowResult) around the engine's max-flow."""

    def __init__(self, eng):
        self.eng = eng

    def solve(self, W):
        return self.eng.mincut(np.asarray(W, np.int64), want_flow=True)


# =================================================================== region
def units_of(name):
    if name == "AB":
        return [lw.unit_A((0, 0)), lw.unit_B((0, 0))]
    if name == "F":
        return [lw.unit_A((a, b)) if t == "A" else lw.unit_B((a, b))
                for t, a, b in ar.a_sites_of_face(0, 0)]
    raise KeyError(name)


class CoreRegionM3:
    """Region with a core-law table at every A-unit (as fcore4612.CoreRegion), engine-backed."""

    def __init__(self, name, engine_bin, log=print):
        t0 = time.time()
        self.name = name
        self.units = units_of(name)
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
        self.tabG, self.tabB, self.posA = [], {}, []
        for k, u in enumerate(self.units):
            dG = kr.frontier_dp(u.G[0], u.G[1], u.tips, [len(u.G[0])])
            if getattr(u, "law", None) is None:
                pa, _ = lp.cyclic_nc_parts(u.tips, u.xy)
                assert pa == self.partsA, "A-unit tip order differs from A(0,0)"
                assert set(dG) <= set(pa)
                for part in pa:
                    dG.setdefault(part, {})
                tG = kr.TileTable(dG, [len(u.G[0])])
                assert tG.parts == self.partsA
                self.posA.append(k)
            else:
                parts = sorted(set(dG) | set(u.law.parts_realised))
                for part in parts:
                    dG.setdefault(part, {})
                tG = kr.TileTable(dG, [len(u.G[0])])
                self.tabB[k] = lw.LawTable(u.law, tG.parts)
            self.tabG.append(tG)
        self.eng = Engine(engine_bin, [t.parts for t in self.tabG], [u.tips for u in self.units],
                          self.boundary, log=log)
        t1 = time.time()
        self.poset = LightNCPoset(self.n)
        for r in self.eng.final:
            assert kr.is_noncrossing_fast(r), "realised partition is crossing"
        self.final_idx = self.poset.index_of(self.eng.final)
        self.poset.check_arcs_refine()
        self.eng.set_poset(self.poset.lo, self.poset.hi, self.poset.N)
        self.crit_sgn = lp.crit_signs(u0.tips, self.partsA)
        self.log = ("%s: n=%d, %d units (%d cores on %d cyclic-NC(6) partitions); engine build "
                    "%.1fs; realised %d of NC(%d)=%d; %d covers verified finer->coarser (%.1fs)"
                    % (name, self.n, len(self.units), len(self.posA), len(self.partsA), t1 - t0,
                       len(self.eng.final), self.n, self.poset.N, self.poset.M, time.time() - t1))

    crit_vec = lp.LPRegion.crit_vec

    def scatter(self, vf):
        out = np.zeros(self.poset.N)
        out[self.final_idx] = vf
        return out

    def P(self, p):
        return self.scatter(self.eng.float([t.eval_float([p]) for t in self.tabG]))

    def Q(self, x, piece):
        tv = [np.asarray(x, float) if k in self.posA else self.tabB[k].eval_float(piece)
              for k in range(len(self.units))]
        return self.scatter(self.eng.float(tv))

    def grad_x(self, gN):
        """Gradient wrt x of gN . Q(x) at the x of the LAST Q() call (sum over core positions)."""
        tb = self.eng.adjoint(np.asarray(gN, float)[self.final_idx])
        return sum(tb[k] for k in self.posA)

    def exact_law(self, tabs_exact):
        vs, den = [], 1
        for v, d in tabs_exact:
            vs.append(v)
            den *= d
        nums = self.eng.exact(vs, den)
        out = [0] * self.poset.N
        for i, z in zip(self.final_idx.tolist(), nums):
            out[i] = z
        return out, den

    def G_exact(self, p):
        return self.exact_law([t.eval_exact([p]) for t in self.tabG])

    def R_exact(self, xs, piece_frac):
        tabs = []
        for k in range(len(self.units)):
            if k in self.posA:
                at = lp.ATable(self.partsA)
                at.x = xs
                tabs.append(at.eval_exact(None))
            else:
                tabs.append(self.tabB[k].eval_exact(piece_frac))
        return self.exact_law(tabs)


def bond_core(reg, h1, h2, b):
    u = lw.unit_A((0, 0))
    sizes = lw.kr_sizes(u.R[1])
    d = kr.frontier_dp(u.R[0], u.R[1], u.tips, sizes)
    for part in reg.partsA:
        d.setdefault(part, {})
    t = kr.TileTable(d, sizes)
    assert t.parts == reg.partsA
    return t.eval_float([h1, h2, b] + [0.0] * (lw.NCLS - 3))


# =================================================================== dense LP (Mehrotra IPM)
def lp_ipm(c, G, h, A, b, tol=1e-10, max_iter=100, z0=None):
    """min c.z  s.t.  G z <= h,  A z = b.  Returns z or None.  Small dense problems only."""
    n, m, pe = len(c), len(h), len(b)
    z = np.zeros(n) if z0 is None else np.array(z0, float)
    s = np.maximum(h - G @ z, 1.0)
    lam = np.ones(m)
    y = np.zeros(pe)
    nrm = 1 + max(np.abs(h).max(), np.abs(c).max())
    for it in range(max_iter):
        rd = c + G.T @ lam + A.T @ y
        re = A @ z - b
        ri = G @ z + s - h
        mu = s @ lam / m
        if (np.abs(rd).max() < tol * nrm and np.abs(re).max() < tol * nrm
                and np.abs(ri).max() < tol * nrm and mu < tol):
            return z
        d = lam / s
        H = G.T @ (d[:, None] * G)
        H[np.diag_indices(n)] += 1e-13 * (1 + np.abs(np.diag(H)).max())
        K = np.zeros((n + pe, n + pe))
        K[:n, :n] = H
        K[:n, n:] = A.T
        K[n:, :n] = A

        def solve(rc):
            # S dlam + Lam ds = rc ; ds = -ri - G dz ; dlam = (rc + Lam(ri + G dz))/s
            rhs1 = -rd - G.T @ ((rc + lam * ri) / s)
            sol = np.linalg.solve(K, np.concatenate([rhs1, -re]))
            dz, dy = sol[:n], sol[n:]
            ds = -ri - G @ dz
            dl = (rc - lam * ds) / s
            return dz, dy, ds, dl

        def step(v, dv):
            neg = dv < 0
            return min(1.0, (-v[neg] / dv[neg]).min()) if neg.any() else 1.0
        try:
            dz, dy, ds, dl = solve(-s * lam)
        except np.linalg.LinAlgError:
            return None
        a = min(step(s, ds), step(lam, dl))
        mu_aff = (s + a * ds) @ (lam + a * dl) / m
        sig = (mu_aff / mu) ** 3
        dz, dy, ds, dl = solve(-s * lam + sig * mu - ds * dl)
        a = 0.99 * min(step(s, ds), step(lam, dl))
        z, y, s, lam = z + a * dz, y + a * dy, s + a * ds, lam + a * dl
        if z0 is not None:
            if not (np.all(np.isfinite(z)) and np.all(np.isfinite(lam))):
                return None
            s = np.maximum(s, 1e-200)
            lam = np.maximum(lam, 1e-200)
    return z


# =================================================================== search
class Search:
    """Trust-region Kelley in (p, x) with a true-feasible incumbent."""

    def __init__(self, reg, piece, x0, p0, log=print, hP=2e-6, margin=0.0):
        self.reg, self.piece, self.log = reg, piece, log
        self.c = np.asarray(reg.crit_vec(piece), float)
        self.N = reg.poset.N
        self.bottom = reg.poset.bottom
        self.cuts = []            # (a, coefp, const, p_k, x_k)
        self.Pcache = {}
        self.nflows = 0
        self.hP = hP
        self.margin = margin
        x0 = np.asarray(x0, float)
        ok, _ = self.check(p0, x0)
        assert ok, "start point infeasible"
        self.inc = (p0, x0)

    def Pv(self, p):
        key = round(p, 12)
        if key not in self.Pcache:
            if len(self.Pcache) > 6:
                self.Pcache.pop(next(iter(self.Pcache)))
            self.Pcache[key] = self.reg.P(p)
        return self.Pcache[key]

    def dP_cut(self, p, U):
        """d/dp P_p(U), from a derivative vector cached on a 1e-5 grid in p (search only)."""
        key = round(p, 5)
        if getattr(self, "_dPkey", None) != key:
            self._dP = (self.reg.P(key + self.hP) - self.reg.P(key - self.hP)) / (2 * self.hP)
            self._dPkey = key
        return float(self._dP[U].sum())

    def check(self, p, x):
        """True float check of P_p >=_st Q(x); returns (ok, U or None).  Leaves the engine's
        forward state at Q(x) (so that grad_x applies to x)."""
        P = self.Pv(p)
        Q = self.reg.Q(x, self.piece)
        r = self.reg.eng.mincut(kr.float_weights(P - Q, self.bottom), want_flow=False)
        self.nflows += 1
        mv = r.minval / float(2 ** kr.KFLOAT)
        self.lastQ = Q
        if mv >= -1e-10:
            return True, None
        return False, (np.asarray(r.U, bool), mv, P, Q)

    def add_cut(self, p, x, U, P, Q):
        g = self.reg.grad_x(U.astype(float))      # engine state is Q(x)
        coefp = self.dP_cut(p, U)
        const = P[U].sum() - Q[U].sum()
        self.cuts.append((g, coefp, const, p, np.array(x)))
        # restore engine forward state to Q(x) not needed (next call re-evaluates)

    def master(self, rho, dpmax, dc):
        p_inc, x_inc = self.inc
        nx = len(x_inc)
        n = nx + 1                    # z = (p, x)
        cobj = np.zeros(n)
        cobj[0] = 1.0
        rows, rhs = [], []
        for g, cp, const, pk, xk in self.cuts:
            # const + cp (p - pk) - g.(x - xk) >= margin   <=>   -cp p + g.x <= const - cp pk + g.xk - margin
            r = np.zeros(n)
            r[0] = -cp
            r[1:] = g
            rows.append(r)
            rhs.append(const - cp * pk + g @ xk - self.margin)
        r = np.zeros(n)
        r[1:] = -self.c
        rows.append(r)
        rhs.append(-dc)                               # c.x >= dc
        lo = np.maximum(0.0, x_inc - rho)
        hi = np.minimum(1.0, x_inc + rho)
        I = np.eye(n)
        for i in range(nx):
            rows.append(I[i + 1])
            rhs.append(hi[i])
            rows.append(-I[i + 1])
            rhs.append(-lo[i])
        rows.append(I[0])
        rhs.append(p_inc + 1e-3)
        rows.append(-I[0])
        rhs.append(-(p_inc - dpmax))
        G = np.array(rows)
        h = np.array(rhs)
        A = np.zeros((1, n))
        A[0, 1:] = 1.0
        z = lp_ipm(cobj, G, h, A, np.array([1.0]))
        if z is None:
            return None
        x = np.maximum(z[1:], 0.0)
        x /= x.sum()
        return z[0], x

    def run(self, budget, rho=0.02, dpmax=2e-4, dc=1e-9, max_iter=10**6, save=None):
        t0 = time.time()
        stall = 0
        it = 0
        while time.time() - t0 < budget and it < max_iter:
            it += 1
            m = self.master(rho, dpmax, dc)
            if m is None:
                self.log("  master LP failed; rho %.3g -> %.3g" % (rho, rho / 2))
                rho /= 2
                if rho < 1e-6:
                    break
                continue
            ph, xh = m
            p_inc = self.inc[0]
            if ph > p_inc - 1e-9:
                self.log("  it %d: master predicts no gain at rho=%.3g (p^=%.9f); converged in box"
                         % (it, rho, ph))
                break
            ok, info = self.check(ph, xh)
            if ok and self.c @ xh > 0:
                dx = np.abs(xh - self.inc[1]).sum()
                self.inc = (ph, xh)
                stall = 0
                rho = min(rho * 1.5, 0.2)
                self.log("  it %d: NEW incumbent p=%.9f crit=%.3e |dx|1=%.3e rho=%.3g cuts=%d "
                         "flows=%d (%.0fs)" % (it, ph, self.c @ xh, dx,
                                               rho, len(self.cuts), self.nflows, time.time() - t0))
                if save:
                    save(self)
                continue
            U, mv, P, Q = info
            self.add_cut(ph, xh, U, P, Q)
            # line search toward the incumbent: x(t) = x_inc + t (xh - x_inc) at the incumbent's p
            # is pointless (same p); instead try the candidate at an intermediate p
            stall += 1
            if it % 10 == 0 or stall % 25 == 0:
                self.log("  it %d: p^=%.9f violated %.3e; inc p=%.9f; cuts=%d flows=%d rho=%.3g "
                         "(%.0fs)" % (it, ph, mv, p_inc, len(self.cuts), self.nflows, rho,
                                      time.time() - t0))
            if stall % 60 == 0:
                rho /= 2
        return self.inc


class Search2:
    """Sequential LP in (p, x) with an L1 trust region around a TRUE-feasible incumbent.  Every
    model cut is the first-order model of  P_p(U) - Q(x)(U) >= 0  at the incumbent (exact adjoint
    gradient; d/dp from a cached derivative vector), so the model error is O(|x - x_inc|_1^2)
    (Q is a cubic whose second-order term is bounded by ~|d|_1^2 on any set U).  Cuts are kept as
    bit-packed up-sets and re-linearised when the incumbent moves."""

    def __init__(self, reg, piece, x0, p0, log=print, hP=2e-6):
        self.reg, self.piece, self.log = reg, piece, log
        self.c = np.asarray(reg.crit_vec(piece), float)
        self.N, self.bottom = reg.poset.N, reg.poset.bottom
        self.hP = hP
        self.pool = []            # packed up-sets
        self.lin = []             # (val, coefp, g) at the incumbent, aligned with pool
        self.nflows = self.nadj = 0
        self._dPkey = None
        self.refresh_tau = 0.05
        x0 = np.asarray(x0, float)
        ok, _ = self._check(p0, x0)
        assert ok, "start point infeasible"
        self._set_inc(p0, x0)

    def _dP(self, p):
        key = round(p, 5)
        if self._dPkey != key:
            self._dPv = (self.reg.P(key + self.hP) - self.reg.P(key - self.hP)) / (2 * self.hP)
            self._dPkey = key
        return self._dPv

    def _check(self, p, x):
        P = self.reg.P(p)
        Q = self.reg.Q(x, self.piece)
        r = self.reg.eng.mincut(kr.float_weights(P - Q, self.bottom), want_flow=False)
        self.nflows += 1
        mv = r.minval / float(2 ** kr.KFLOAT)
        return mv >= -1e-10, (np.asarray(r.U, bool), mv)

    def _lin_at_inc(self, U):
        """first-order data of cut U at the incumbent; engine forward state must be Q(x_inc)."""
        g = self.reg.grad_x(U.astype(float))
        self.nadj += 1
        return (float(self.Pinc[U].sum() - self.Qinc[U].sum()), float(self._dPinc[U].sum()), g)

    def _set_inc(self, p, x):
        self.inc = (p, x)
        dP = self._dP(p)
        self._dPinc = dP.copy()
        self.Pinc = self.reg.P(p)
        self.Qinc = self.reg.Q(x, self.piece)        # engine state = Q(x_inc)
        # exact value and d/dp of every pool cut at the new incumbent (cheap); the x-gradient is
        # recomputed (one adjoint pass) only for cuts that can become active in the trust region
        new = []
        for b, old in zip(self.pool, self.lin):
            U = np.unpackbits(b, count=self.N).astype(bool)
            val = float(self.Pinc[U].sum() - self.Qinc[U].sum())
            if val < self.refresh_tau:
                new.append(self._lin_at_inc(U))
            else:
                new.append((val, float(self._dPinc[U].sum()), old[2]))
        self.lin = new

    def _add(self, U):
        b = np.packbits(U)
        for o in self.pool:
            if np.array_equal(o, b):
                return False
        self.reg.Q(self.inc[1], self.piece)          # restore engine state Q(x_inc)
        self.pool.append(b)
        self.lin.append(self._lin_at_inc(U))
        return True

    def master(self, r1, dpmax, dc):
        p_inc, x_inc = self.inc
        nx = len(x_inc)
        n = 1 + 2 * nx                 # z = (p, d+, d-), x = x_inc + d+ - d-
        cobj = np.zeros(n)
        cobj[0] = 1.0
        rows, rhs = [], []
        for val, cp, g in self.lin:
            # val + cp (p - p_inc) - g.d >= 0
            r = np.zeros(n)
            r[0] = -cp
            r[1:1 + nx] = g
            r[1 + nx:] = -g
            rows.append(r)
            rhs.append(val - cp * p_inc)
        r = np.zeros(n)                # c.(x_inc + d) >= dc
        r[1:1 + nx] = -self.c
        r[1 + nx:] = self.c
        rows.append(r)
        rhs.append(self.c @ x_inc - dc)
        for i in range(nx):            # x_inc + d+ - d- >= 0 ; d+ <= 1 - x_inc ; d± >= 0
            r = np.zeros(n)
            r[1 + i] = -1.0
            r[1 + nx + i] = 1.0
            rows.append(r)
            rhs.append(x_inc[i])
            r = np.zeros(n)
            r[1 + i] = -1.0
            rows.append(r)
            rhs.append(0.0)
            r = np.zeros(n)
            r[1 + nx + i] = -1.0
            rows.append(r)
            rhs.append(0.0)
        r = np.zeros(n)
        r[1:] = 1.0
        rows.append(r)
        rhs.append(r1)                 # L1 trust region
        r = np.zeros(n)
        r[0] = 1.0
        rows.append(r)
        rhs.append(p_inc + 1e-3)
        r = np.zeros(n)
        r[0] = -1.0
        rows.append(r)
        rhs.append(-(p_inc - dpmax))
        A = np.zeros((1, n))
        A[0, 1:1 + nx] = 1.0
        A[0, 1 + nx:] = -1.0
        z = lp_ipm(cobj, np.array(rows), np.array(rhs), A, np.array([0.0]))
        if z is None:
            return None
        x = np.maximum(x_inc + z[1:1 + nx] - z[1 + nx:], 0.0)
        return z[0], x / x.sum()

    def run(self, budget, r1=0.01, dpmax=2e-4, dc=1e-9, save=None, r1min=1e-5):
        t0 = time.time()
        it = 0
        while time.time() - t0 < budget:
            it += 1
            m = self.master(r1, dpmax, dc)
            if m is None:
                r1 /= 2
                self.log("  master LP failed; r1 -> %.3g" % r1)
                if r1 < r1min:
                    break
                continue
            ph, xh = m
            p_inc = self.inc[0]
            if ph > p_inc - 1e-9:
                self.log("  it %d: model predicts no gain (r1 = %.3g)" % (it, r1))
                if r1 < 1e-3:
                    break
                r1 /= 2
                continue
            ok, (U, mv) = self._check(ph, xh)
            if ok and self.c @ xh > 0:
                dx = np.abs(xh - self.inc[1]).sum()
                r1 = min(2 * r1, 0.2) if dx > 0.9 * r1 else r1
                self.refresh_tau = 5 * r1
                self._set_inc(ph, xh)
                self.log("  it %d: NEW incumbent p=%.9f (gain %.2e) crit=%.2e |dx|1=%.2e r1=%.3g "
                         "cuts=%d flows=%d adj=%d (%.0fs)"
                         % (it, ph, p_inc - ph, self.c @ xh, dx, r1, len(self.pool),
                            self.nflows, self.nadj, time.time() - t0))
                if save:
                    save(self)
                continue
            new = self._add(U)
            if not new:
                r1 /= 2
                if r1 < r1min:
                    self.log("  trust region collapsed")
                    break
            if it % 10 == 0 or not new:
                self.log("  it %d: p^=%.9f violated %.2e (%s cut); inc p=%.9f; cuts=%d r1=%.3g "
                         "flows=%d (%.0fs)" % (it, ph, mv, "new" if new else "known", p_inc,
                                               len(self.pool), r1, self.nflows, time.time() - t0))
        return self.inc


def piece_jac(tab, piece):
    """d t / d (alpha, beta, gamma1, gamma2) of a B-piece LawTable at `piece` (eps dependent)."""
    pr = np.array([float(v) for v in lw.piece_probs(piece)])
    ci = tab.cidx
    D = np.zeros((len(tab.parts), 5))
    for pos in range(3):
        o = [q for q in range(3) if q != pos]
        w = pr[ci[:, o[0]]] * pr[ci[:, o[1]]]
        np.add.at(D, (tab.target, ci[:, pos]), w)
    return D[:, :4] - D[:, 4:5]


class Search3:
    """As Search2, plus the B-piece law (alpha, beta, gamma1, gamma2) as 4 further variables, and a
    curvature margin kappa * r1^2 on every model cut (adapted on failures) instead of a pure
    trust-region collapse.  Every incumbent is TRUE-feasible (float max-flow on the true laws)."""

    def __init__(self, reg, piece, x0, p0, log=print, hP=2e-6, opt_piece=True):
        self.reg, self.log = reg, log
        self.piece = tuple(float(v) for v in piece)
        self.N, self.bottom = reg.poset.N, reg.poset.bottom
        self.hP, self.opt_piece = hP, opt_piece
        self.pool, self.lin = [], []
        self.nflows = self.nadj = 0
        self._dPkey = None
        self.refresh_tau = 0.05
        self.kappa = 0.1
        x0 = np.asarray(x0, float)
        ok, _ = self._check(p0, x0, self.piece)
        assert ok, "start point infeasible"
        self._set_inc(p0, x0, self.piece)

    def cvec(self, piece):
        return np.asarray(self.reg.crit_vec(piece), float)

    def cjac(self, piece, h=1e-6):
        out = np.zeros((132, 4))
        for i in range(4):
            a = list(piece)
            b = list(piece)
            a[3 + i] += h
            b[3 + i] -= h
            out[:, i] = (self.cvec(tuple(a)) - self.cvec(tuple(b))) / (2 * h)
        return out

    _dP = Search2._dP

    def _check(self, p, x, piece):
        P = self.reg.P(p)
        Q = self.reg.Q(x, piece)
        r = self.reg.eng.mincut(kr.float_weights(P - Q, self.bottom), want_flow=False)
        self.nflows += 1
        mv = r.minval / float(2 ** kr.KFLOAT)
        return mv >= -1e-10, (np.asarray(r.U, bool), mv)

    def _grad(self, U):
        tb = self.reg.eng.adjoint(U.astype(float)[self.reg.final_idx])
        self.nadj += 1
        gx = sum(tb[k] for k in self.reg.posA)
        gp = sum(tb[k] @ self.PJ[k] for k in self.reg.tabB)
        return gx, gp

    def _lin_at_inc(self, U):
        gx, gp = self._grad(U)
        return (float(self.Pinc[U].sum() - self.Qinc[U].sum()), float(self._dPinc[U].sum()), gx, gp)

    def _set_inc(self, p, x, piece):
        self.inc = (p, x, piece)
        self._dPinc = self._dP(p).copy()
        self.Pinc = self.reg.P(p)
        self.PJ = {k: piece_jac(t, piece) for k, t in self.reg.tabB.items()}
        self.c = self.cvec(piece)
        self.CJ = self.cjac(piece)
        self.Qinc = self.reg.Q(x, piece)
        new = []
        for b, old in zip(self.pool, self.lin):
            U = np.unpackbits(b, count=self.N).astype(bool)
            val = float(self.Pinc[U].sum() - self.Qinc[U].sum())
            if val < self.refresh_tau:
                new.append(self._lin_at_inc(U))
            else:
                new.append((val, float(self._dPinc[U].sum()), old[2], old[3]))
        self.lin = new

    def _add(self, U):
        b = np.packbits(U)
        for o in self.pool:
            if np.array_equal(o, b):
                return False
        self.reg.Q(self.inc[1], self.inc[2])          # engine state = Q(x_inc)
        self.pool.append(b)
        self.lin.append(self._lin_at_inc(U))
        return True

    def master(self, r1, rp, dpmax, dc):
        p_inc, x_inc, pc_inc = self.inc
        nx = len(x_inc)
        npc = 4 if self.opt_piece else 0
        n = 1 + 2 * nx + npc            # z = (p, d+, d-, dpiece)
        o = 1 + 2 * nx
        rows, rhs = [], []

        def row():
            return np.zeros(n)
        km = self.kappa * r1          # curvature margin kappa * r1 * |d|_1 (zero at d = 0)
        for val, cp, gx, gp in self.lin:
            r = row()
            r[0] = -cp
            r[1:1 + nx] = gx + km
            r[1 + nx:o] = -gx + km
            if npc:
                r[o:] = gp
            rows.append(r)
            rhs.append(val - cp * p_inc)
        # crit: c.x + (CJ dpiece).x_inc >= dc   (linearised in the piece)
        r = row()
        r[1:1 + nx] = -self.c
        r[1 + nx:o] = self.c
        if npc:
            r[o:] = -(x_inc @ self.CJ)
        rows.append(r)
        rhs.append(self.c @ x_inc - dc)
        for i in range(nx):
            r = row()
            r[1 + i] = -1.0
            r[1 + nx + i] = 1.0
            rows.append(r)
            rhs.append(x_inc[i])
            r = row()
            r[1 + i] = -1.0
            rows.append(r)
            rhs.append(0.0)
            r = row()
            r[1 + nx + i] = -1.0
            rows.append(r)
            rhs.append(0.0)
        r = row()
        r[1:o] = 1.0
        rows.append(r)
        rhs.append(r1)
        if npc:
            pr = np.array(pc_inc[3:7])
            for i in range(4):
                r = row()
                r[o + i] = 1.0
                rows.append(r)
                rhs.append(rp)
                r = row()
                r[o + i] = -1.0
                rows.append(r)
                rhs.append(rp)
                r = row()                      # piece entries >= 1e-6
                r[o + i] = -1.0
                rows.append(r)
                rhs.append(pr[i] - 1e-6)
            r = row()                          # eps = 1 - sum >= 1e-6
            r[o:] = 1.0
            rows.append(r)
            rhs.append(1 - pr.sum() - 1e-6)
        r = row()
        r[0] = 1.0
        rows.append(r)
        rhs.append(p_inc + 1e-3)
        r = row()
        r[0] = -1.0
        rows.append(r)
        rhs.append(-(p_inc - dpmax))
        A = np.zeros((1, n))
        A[0, 1:1 + nx] = 1.0
        A[0, 1 + nx:o] = -1.0
        cobj = row()
        cobj[0] = 1.0
        z0 = row()
        z0[0] = p_inc + 5e-4
        z = lp_ipm(cobj, np.array(rows), np.array(rhs), A, np.array([0.0]), z0=z0)
        if z is None:
            return None
        x = np.maximum(x_inc + z[1:1 + nx] - z[1 + nx:o], 0.0)
        pc = pc_inc
        if npc:
            pc = tuple(pc_inc[:3]) + tuple(float(v) for v in np.array(pc_inc[3:7]) + z[o:])
        return z[0], x / x.sum(), pc

    def run(self, budget, r1=0.01, dpmax=2e-4, dc=1e-9, save=None, r1min=1e-5):
        t0 = time.time()
        it = 0
        while time.time() - t0 < budget:
            it += 1
            rp = r1 / 10
            m = self.master(r1, rp, dpmax, dc)
            if m is None:
                r1 /= 2
                self.log("  master LP failed; r1 -> %.3g" % r1)
                if r1 < r1min:
                    break
                continue
            ph, xh, pch = m
            p_inc = self.inc[0]
            if not (np.isfinite(ph) and np.all(np.isfinite(xh)) and lw.feasible(pch)):
                r1 /= 2
                self.log("  it %d: master returned an unusable point (p %s, x finite %s, piece %s); r1 -> %.3g" % (it, ph, np.all(np.isfinite(xh)), pch[3:], r1))
                if r1 < r1min:
                    break
                continue
            if ph > p_inc - 1e-9:
                self.log("  it %d: model predicts no gain (r1 = %.3g, kappa = %.3g)"
                         % (it, r1, self.kappa))
                if r1 < 1e-4:
                    break
                r1 /= 2
                continue
            ok, (U, mv) = self._check(ph, xh, pch)
            if ok and not self.cvec(pch) @ xh > 0:
                dc = max(dc * 10, 1e-8)       # crit is cubic in the piece law: ask for more margin
                self.log("  it %d: dominance holds but crit <= 0 (piece nonlinearity); dc -> %.1e"
                         % (it, dc))
                continue
            if ok and lw.feasible(pch):
                dc = max(dc / 3, 1e-9)
                dx = np.abs(xh - self.inc[1]).sum()
                dpc = np.abs(np.array(pch[3:]) - np.array(self.inc[2][3:])).sum()
                r1 = min(2 * r1, 0.2) if dx > 0.9 * r1 else r1
                self.kappa = max(self.kappa * 0.8, 1e-3)
                self.refresh_tau = 5 * r1
                self._set_inc(ph, xh, pch)
                self.log("  it %d: NEW incumbent p=%.9f (gain %.2e) crit=%.2e |dx|1=%.2e "
                         "|dpiece|1=%.2e r1=%.3g kappa=%.3g cuts=%d flows=%d adj=%d (%.0fs)"
                         % (it, ph, p_inc - ph, self.c @ xh, dx, dpc, r1, self.kappa,
                            len(self.pool), self.nflows, self.nadj, time.time() - t0))
                if save:
                    save(self)
                continue
            new = self._add(U)
            if not new:
                self.kappa = min(self.kappa * 3, 30.0)
                r1 *= 0.7
                if r1 < r1min:
                    self.log("  trust region collapsed")
                    break
            if it % 10 == 0 or not new:
                self.log("  it %d: p^=%.9f violated %.2e (%s cut); inc p=%.9f; cuts=%d r1=%.3g "
                         "kappa=%.3g flows=%d (%.0fs)"
                         % (it, ph, mv, "new" if new else "known", p_inc, len(self.pool), r1,
                            self.kappa, self.nflows, time.time() - t0))
        return self.inc


# =================================================================== certificate
def certify(reg, piece_frac, x, p_frac, K=kr.KEXACT, den=10**12):
    t0 = time.time()
    xs = lp.rationalise(x, den)
    assert all(v >= 0 for v in xs) and sum(xs) == 1
    assert lw.feasible(tuple(Fraction(t) for t in piece_frac))
    cvec = reg.crit_vec(piece_frac, exact=True)
    crit = sum(a * b for a, b in zip(cvec, xs))
    if crit <= 0:
        return {"ok": False, "why": "crit <= 0 after rounding (%.3e)" % float(crit)}
    Pn, Pd = reg.G_exact(p_frac)
    Qn, Qd = reg.R_exact(xs, piece_frac)
    assert sum(Pn) == Pd and sum(Qn) == Qd and min(Pn) >= 0 and min(Qn) >= 0
    dd = Pd * Qd
    W = [((pp * Qd - q * Pd) << K) // dd for q, pp in zip(Qn, Pn)]
    del Pn, Qn
    W[reg.poset.bottom] = 1 << (K + 1)
    Wnp = np.array(W, dtype=np.int64)
    assert all(int(a) == b for a, b in zip(Wnp.tolist(), W))
    res = reg.eng.mincut(Wnp, want_flow=True)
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


# =================================================================== main
def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--region", default="F")
    ap.add_argument("--engine", required=True)
    ap.add_argument("--start", default="0.675039,0.724414,0.716691121571")
    ap.add_argument("--start-x", default=None, help="json file with a core law x to start from")
    ap.add_argument("--piece", default="109709/200000,17633/250000,182643/1000000,185143/1000000")
    ap.add_argument("--p0", type=float, default=0.708979)
    ap.add_argument("--rho", type=float, default=0.02)
    ap.add_argument("--method", default="slp", choices=["slp", "slp3", "kelley"])
    ap.add_argument("--r1", type=float, default=0.01, help="initial L1 trust radius (slp)")
    ap.add_argument("--dpmax", type=float, default=2e-4)
    ap.add_argument("--budget", type=float, default=600)
    ap.add_argument("--save", default=None, help="json file for the incumbent")
    ap.add_argument("--certify", action="store_true")
    ap.add_argument("--cert-p", default=None, help="certify at this p (fraction); default: "
                    "incumbent rounded up to 7 digits")
    ap.add_argument("--selftest", action="store_true")
    ap.add_argument("--fix-piece", action="store_true", help="slp3: keep the piece law fixed")
    ap.add_argument("--cert-out", default=None, help="json with the exact certificate data")
    args = ap.parse_args(argv)

    def log(m):
        print(m, flush=True)
    T0 = time.time()
    log("fcore_m3.py %s (python %s, numpy %s)" % (" ".join(sys.argv[1:] if argv is None else argv),
                                                   sys.version.split()[0], np.__version__))
    reg = CoreRegionM3(args.region, args.engine, log=log)
    log(reg.log)
    piece_frac = (Fraction(0),) * 3 + tuple(Fraction(s) for s in args.piece.split(","))
    piece = tuple(float(v) for v in piece_frac)
    if args.start_x:
        with open(args.start_x) as f:
            d = json.load(f)
        x0 = np.array(d["x"], float)
        p0 = d.get("p", args.p0) if args.p0 is None else args.p0
    else:
        h1, h2, b = (float(s) for s in args.start.split(","))
        x0 = bond_core(reg, h1, h2, b)
        p0 = args.p0
    c = np.asarray(reg.crit_vec(piece), float)
    log("  start: crit(x0) = %.3e, p0 = %.9f" % (c @ x0, p0))
    if args.selftest:
        selftest(reg, piece, x0, log)
        return

    def save(s):
        if args.save:
            with open(args.save, "w") as f:
                pc = args.piece
                if len(s.inc) == 3:          # slp3: piece law optimised too (den 10^12)
                    pc = ",".join(str(Fraction(round(v * 10**12), 10**12)) for v in s.inc[2][3:7])
                json.dump({"p": s.inc[0], "x": s.inc[1].tolist(), "piece": pc,
                           "region": args.region}, f)
    best = None
    if args.budget > 0:
        if args.method == "kelley":
            S = Search(reg, piece, x0, p0, log=log)
            log("  start point true-feasible at p0 (float check)")
            best = S.run(args.budget, rho=args.rho, dpmax=args.dpmax, save=save)
        elif args.method == "slp":
            S = Search2(reg, piece, x0, p0, log=log)
            log("  start point true-feasible at p0 (float check)")
            best = S.run(args.budget, r1=args.r1, dpmax=args.dpmax, save=save)
        else:
            S = Search3(reg, piece, x0, p0, log=log, opt_piece=not args.fix_piece)
            log("  start point true-feasible at p0 (float check)")
            best = S.run(args.budget, r1=args.r1, dpmax=args.dpmax, save=save)
        log("  best float: p=%.9f crit=%.3e flows=%d (%.0fs)"
            % (best[0], c @ best[1], S.nflows, time.time() - T0))
        save(S)
    else:
        best = (p0, x0)
    if args.certify:
        p = Fraction(args.cert_p) if args.cert_p else \
            Fraction(math.ceil((best[0] + 2e-8) * 10**7), 10**7)
        for _ in range(3):
            cc = certify(reg, piece_frac, best[1], p)
            log("  CERT " + fmt_cert(cc))
            if cc["ok"]:
                log("  core law x (den 10^12, order of lp4612.cyclic_nc_parts): %s"
                    % ",".join(str(int(v * 10**12)) for v in cc["xs"]))
                if args.cert_out:
                    u0 = lw.unit_A((0, 0))
                    with open(args.cert_out, "w") as f:
                        json.dump({"p": str(cc["p"]), "piece": args.piece.split(","),
                                   "x_den": 10**12,
                                   "x_num": [int(v * 10**12) for v in cc["xs"]],
                                   "parts": [list(r) for r in reg.partsA],
                                   "tips_xy": [list(u0.xy[v]) for v in u0.tips],
                                   "crit": str(cc["crit"]),
                                   "mu": {k: str(v) for k, v in cc["mu"].items()},
                                   "flow_sha": cc["flow_sha"], "W_sha": cc["W_sha"],
                                   "x_sha": cc["x_sha"]}, f, indent=0)
                break
            p += Fraction(1, 10**7)
    reg.eng.close()
    log("total runtime %.1fs" % (time.time() - T0))


def selftest(reg, piece, x0, log):
    """Engine checks: adjoint gradient vs central differences on random up-set weights; Euler
    identity grad . x = k * (g . Q) for k cores; max-flow vs closure_flow-equivalent PyClosure on
    a small region."""
    rng = np.random.default_rng(5)
    Q = reg.Q(x0, piece)
    g = rng.standard_normal(reg.poset.N)
    gr = reg.grad_x(g)
    k = len(reg.posA)
    e1 = abs(gr @ x0 - k * (g @ Q)) / (1 + abs(g @ Q))
    errs = []
    for i in rng.choice(len(x0), 6, replace=False):
        e = np.zeros(len(x0))
        e[i] = 1e-4
        fd = (g @ reg.Q(x0 + e, piece) - g @ reg.Q(x0 - e, piece)) / 2e-4
        errs.append(abs(fd - gr[i]) / (1 + abs(gr[i])))
    log("  [selftest] Euler identity rel err %.2e; adjoint vs central differences max rel err %.2e"
        % (e1, max(errs)))
    assert e1 < 1e-9 and max(errs) < 1e-7
    if reg.poset.N < 5000:
        pc = kr.PyClosure(reg.poset.N, reg.poset.lo, reg.poset.hi)
        for _ in range(5):
            W = rng.integers(-10**6, 10**6, reg.poset.N)
            a = reg.eng.mincut(W, want_flow=True)
            b = pc.solve(W)
            assert a.minval == b.minval
            if a.minval >= 0:
                assert kr.verify_flow(reg.poset.N, reg.poset.lo, reg.poset.hi, W, a.flow)
            else:
                assert kr.verify_cut(reg.poset.lo, reg.poset.hi, W, a.U, a.minval)
        log("  [selftest] engine max-flow == PyClosure on 5 random weight vectors")
    log("  [selftest] passed")


if __name__ == "__main__":
    main()
