"""Hara-Slade-Sokal (HSS 1993) loop-erasure lower bounds on the SAW connective
constant of Z^d, reproduced and generalised.  See notes/z3-lower-opus.md.

Ingredients
-----------
1. SRW critical Green function C(x) = C_0(0,x;1/2d), d >= 3, by the 1-D Bessel
   integral C(x) = d * int_0^inf prod_i e^{-u} I_{|x_i|}(u) du (HSS (A.4)),
   trapezoid rule in v = log u plus an analytic large-u tail.  Float64; checked
   against HSS Table 4 (10 digits) and Watson's closed form for C(0) in d = 3.
   NOT interval-certified (see notes, "rigour").
2. Non-backtracking (memory-2) walk Green function between directed edges at the
   critical point z = 1/(2d-1), in closed form through C (derived in the notes):
     G_ab(x) = [d_ab d_x0 - z d_{b,-a} d_{x,b}]/(1-z^2)
               + K [C(x-b) - z C(x) - z C(x-b+a) + z^2 C(x+a)],
     K = z/((1-z^2)(1+(2d-1)z^2)),  with C taken at z' = z/(1+(2d-1)z^2) = 1/2d.
   State (h, a) = walk currently at h having arrived by step a; x = h2 - h1.
3. Taboo sets by first-entrance (Schur complement) over the states K whose head
   lies in the taboo set A:  G^A = G - G[.,K] G[K,K]^{-1} G[K,.].
4. Loop weights  Ct(A, e) = memory-2 loops at 0 avoiding A whose penultimate
   vertex is not e, at z = 1/(2d-1)  (HSS (2.36)/(3.18)).
5. Bounds:
   - HSS (2.39): mu >= (2d-1) / max_{A,e} Ct(A,e)      ('worst case')
   - HSS (2.65) straight/bent optimisation               ('opt')
   - Hoelder/automaton bound (new, notes Thm 2): for any finite automaton that
     accepts every SAW and remembers a set R(q) of visited vertices,
       mu >= (2d-1) * ((2d-1)/lambda_p)^(1/(p-1))   for every p > 1,
     lambda_p >= rho(T_p),  T_p(q,q') = sum_{steps b: q->q'} Ct(R(q), b)^p.

Usage:
  python z3_lower.py hss            # reproduce HSS Table 2 rows (d = 3..6)
  python z3_lower.py auto --mode window --k 6 [--d 3]
  python z3_lower.py auto --mode pt --k 10
"""

import argparse
import itertools
import math
import sys
import time

import numpy as np

# ---------------------------------------------------------------------------
# 1. SRW critical Green function
# ---------------------------------------------------------------------------


def _scaled_bessel_table(nmax, u):
    """f[N, j] = exp(-u_j) I_N(u_j) for N = 0..nmax (float64)."""
    u = np.asarray(u, dtype=float)
    f = np.empty((nmax + 1, u.size))
    small = u <= 500.0
    # small/moderate u: Miller backward recurrence normalised by e^{-u} I_0(u)
    if small.any():
        us = u[small]
        nstart = nmax + 60 + int(4 * math.sqrt(us.max()) + 10)
        r = np.zeros(us.size)  # r_n = I_{n+1}/I_n
        ratios = np.empty((nmax + 1, us.size))
        for n in range(nstart, 0, -1):
            r = 1.0 / (2.0 * n / us + r)  # r_{n-1} = I_n / I_{n-1}
            if n - 1 <= nmax:
                ratios[n - 1] = r
        f0 = np.exp(-us) * np.i0(us)
        f[0, small] = f0
        cur = f0
        for n in range(1, nmax + 1):
            cur = cur * ratios[n - 1]
            f[n, small] = cur
    big = ~small
    if big.any():
        ub = u[big]
        pref = 1.0 / np.sqrt(2 * math.pi * ub)
        for n in range(nmax + 1):
            mu4 = 4.0 * n * n
            term = np.ones(ub.size)
            s = np.ones(ub.size)
            for m in range(1, 40):
                term = term * (-(mu4 - (2 * m - 1) ** 2) / (8.0 * m * ub))
                s = s + term
                if np.max(np.abs(term)) < 1e-18:
                    break
            f[n, big] = pref * s
    return f


class SRWGreen:
    """Critical SRW Green function C(x) on Z^d for |x|_1 <= R (dict on sorted |x|)."""

    def __init__(self, d, R, h=0.02, vmin=-36.0, U=1e7, zp=None):
        """zp = SRW fugacity z' <= 1/(2d) (default critical).  Subcritical:
        C(x) = (1/2z') int_0^inf e^{-u(1/(2z') - d)} prod_i e^{-u} I_{x_i}(u) du."""
        self.d, self.R = d, R
        crit = zp is None or abs(zp - 1.0 / (2 * d)) < 1e-15
        self.zp = 1.0 / (2 * d) if zp is None else zp
        if not crit:
            U = 200.0 / (1.0 / (2 * self.zp) - d) + 50.0
        v = np.arange(vmin, math.log(U) + 1e-12, h)
        u = np.exp(v)
        w = np.full(v.size, h)
        w[0] = w[-1] = h / 2
        w = w * u  # du = u dv
        if not crit:
            w = w * np.exp(-u * (1.0 / (2 * self.zp) - d))
        f = _scaled_bessel_table(R, u)
        self.vals = {}
        for key in self._keys(d, R):
            prod = np.ones(u.size)
            for n in key:
                prod = prod * f[n]
            integral = float(np.dot(w, prod))
            # analytic tail int_U^inf (2 pi u)^{-d/2} [1 - S1/u + S2/u^2] du
            a1 = [(4 * n * n - 1) / 8.0 for n in key]
            a2 = [(4 * n * n - 1) * (4 * n * n - 9) / 128.0 for n in key]
            S1 = sum(a1)
            S2 = sum(a2) + sum(a1[i] * a1[j] for i in range(d) for j in range(i + 1, d))
            c = (2 * math.pi) ** (-d / 2)
            Ue = float(np.exp(v[-1]))
            tail = c * (Ue ** (1 - d / 2) / (d / 2 - 1)
                        - S1 * Ue ** (-d / 2) / (d / 2)
                        + S2 * Ue ** (-d / 2 - 1) / (d / 2 + 1))
            # Euler-Maclaurin end correction -(h^2/12) F'(v_max), F(v) = u g(u):
            # F ~ c u^{1-d/2} (1 - S1/u)  =>  dF/dv = c[(1-d/2) u^{1-d/2} + (d/2) S1 u^{-d/2}]
            dF = c * ((1 - d / 2) * Ue ** (1 - d / 2) + (d / 2) * S1 * Ue ** (-d / 2))
            em = -(h * h / 12.0) * dF
            if crit:
                self.vals[key] = d * (integral + tail + em)
            else:
                self.vals[key] = integral / (2 * self.zp)

    @staticmethod
    def _keys(d, R):
        def rec(prefix, maxv, left, slots):
            if slots == 0:
                yield tuple(prefix)
                return
            for a in range(min(maxv, left), -1, -1):
                yield from rec(prefix + [a], a, left - a, slots - 1)
        yield from rec([], R, R, d)

    def __call__(self, x):
        key = tuple(sorted((abs(c) for c in x), reverse=True))
        if sum(key) > self.R:
            raise KeyError(f'C({x}) outside table (R={self.R})')
        return self.vals[key]

    def table(self):
        """Flat lookup table over sorted |x| (descending), base R+1 encoding."""
        d, R = self.d, self.R
        tab = np.full((R + 1) ** d, np.nan)
        for key, val in self.vals.items():
            idx = 0
            for c in key:
                idx = idx * (R + 1) + c
            tab[idx] = val
        return tab


def watson_c0_d3():
    """Watson's closed form: C(0) on Z^3 = sqrt(6)/(32 pi^3) G(1/24)G(5/24)G(7/24)G(11/24)."""
    g = math.gamma
    return math.sqrt(6) / (32 * math.pi ** 3) * g(1 / 24) * g(5 / 24) * g(7 / 24) * g(11 / 24)


# ---------------------------------------------------------------------------
# 2./3. memory-2 (non-backtracking) edge Green function and taboo sets
# ---------------------------------------------------------------------------


def directions(d):
    out = []
    for i in range(d):
        for s in (1, -1):
            v = [0] * d
            v[i] = s
            out.append(tuple(v))
    return out


def taboo_states(A, dirs, entering=True):
    """States (head, dir index) through which a walk first enters the taboo set A.
    entering=False: all 2d|A| states with head in A.  entering=True: only those whose
    tail a - gamma is outside A (a first entrance into A always uses such an edge;
    Lemma B holds with either choice)."""
    Aset = set(map(tuple, A))
    out = []
    for a in A:
        for i, g in enumerate(dirs):
            if entering and tuple(p - q for p, q in zip(a, g)) in Aset:
                continue
            out.append((tuple(a), i))
    return out


class NRW:
    """Critical memory-2 walk on Z^d, z = 1/(2d-1)."""

    def __init__(self, green):
        """Memory-2 walk at the fugacity z matched to green.zp:
        z' = z/(1+(2d-1)z^2)  (critical: z = 1/(2d-1) <-> z' = 1/2d)."""
        self.C = green
        d = green.d
        self.d = d
        zp = green.zp
        # solve (2d-1) zp z^2 - z + zp = 0 for the small root
        q = 2 * d - 1
        self.z = z = (1 - math.sqrt(max(0.0, 1 - 4 * q * zp * zp))) / (2 * q * zp)
        self.K = z / ((1 - z * z) * (1 + (2 * d - 1) * z * z))
        self.dirs = directions(d)
        self.dirarr = np.array(self.dirs)
        self.neg = [self.dirs.index(tuple(-c for c in a)) for a in self.dirs]
        self.R = green.R
        self.Ctab = green.table()
        self.entering = True

    def _C(self, X):
        """Vectorised C lookup; X is (..., d) integer array."""
        R = self.R
        Y = -np.sort(-np.abs(X), axis=-1)
        if Y.sum(axis=-1).max() > R:
            raise KeyError('Green table too small; increase R')
        idx = np.zeros(Y.shape[:-1], dtype=np.int64)
        for i in range(self.d):
            idx = idx * (R + 1) + Y[..., i]
        return self.Ctab[idx]

    def G(self, ia, ib, X):
        """Edge Green function G_{ab}(x), vectorised: ia, ib int arrays, X (..., d)."""
        z, K = self.z, self.K
        a = self.dirarr[ia]
        b = self.dirarr[ib]
        val = K * (self._C(X - b) - z * self._C(X) - z * self._C(X - b + a) + z * z * self._C(X + a))
        x0 = np.all(X == 0, axis=-1)
        xb = np.all(X == b, axis=-1)
        same = (ia == ib)
        rev = (np.asarray(self.neg)[ia] == ib)
        val = val + (same & x0) / (1 - z * z) - z * (rev & xb) / (1 - z * z)
        return val

    def state_matrix(self, S1, S2):
        """Matrix G[(h1,a1),(h2,a2)] for lists of states (h, dir_index)."""
        H1 = np.array([h for h, _ in S1]).reshape(-1, 1, self.d)
        H2 = np.array([h for h, _ in S2]).reshape(1, -1, self.d)
        A1 = np.array([a for _, a in S1]).reshape(-1, 1)
        A2 = np.array([a for _, a in S2]).reshape(1, -1)
        X = H2 - H1
        A1b = np.broadcast_to(A1, X.shape[:2])
        A2b = np.broadcast_to(A2, X.shape[:2])
        return self.G(A1b, A2b, X)

    def loop_matrix(self, A):
        """M[f, b] = generating function of memory-2 walks that start with the step
        0 -> f (f not in A), avoid A, and end at 0 arriving by step b (i.e. the
        penultimate vertex is -b).  Weight z per step after the first; the factor z
        of the first step is applied by the caller."""
        d = self.d
        Aset = [tuple(a) for a in A]
        U = [(f, i) for i, f in enumerate(self.dirs)]
        V = [((0,) * d, i) for i in range(2 * d)]
        GUV = self.state_matrix(U, V)
        if Aset:
            Kst = taboo_states(Aset, self.dirs, entering=self.entering)
            GUK = self.state_matrix(U, Kst)
            GKK = self.state_matrix(Kst, Kst)
            GKV = self.state_matrix(Kst, V)
            M = GUV - GUK @ np.linalg.solve(GKK, GKV)
        else:
            M = GUV
        for i, f in enumerate(self.dirs):
            if f in Aset:
                M[i, :] = 0.0
        return M

    def loop_weights(self, A):
        """Return (C2^A(0,0), {e: Ct(A,e)} for neighbours e not in A)."""
        z = self.z
        M = self.loop_matrix(A)
        Aset = set(tuple(a) for a in A)
        total = 1.0 + z * M.sum()
        out = {}
        for e in self.dirs:
            if e in Aset:
                continue
            # penultimate vertex g = -b must differ from e  <=>  b != -e
            ib_bad = self.dirs.index(tuple(-c for c in e))
            out[e] = 1.0 + z * (M.sum() - M[:, ib_bad].sum())
        return total, out

    def two_point(self, A, x):
        """C2^A(0, x) for x != 0 (memory-2 walks 0 -> x avoiding A)."""
        d = self.d
        Aset = [tuple(a) for a in A]
        U = [(f, i) for i, f in enumerate(self.dirs) if f not in Aset]
        V = [(tuple(x), i) for i in range(2 * d)]
        M = self.state_matrix(U, V)
        if Aset:
            Kst = [(a, i) for a in Aset for i in range(2 * d)]
            M = M - self.state_matrix(U, Kst) @ np.linalg.solve(
                self.state_matrix(Kst, Kst), self.state_matrix(Kst, V))
        return self.z * M.sum()


def srw_loop(green, A):
    """C_0^A(0,0) at 1/2d by vertex Schur complement (memory 0)."""
    A = [tuple(a) for a in A]
    if not A:
        return green((0,) * green.d)
    o = (0,) * green.d
    c00 = green(o)
    cA0 = np.array([green(a) for a in A])
    cAA = np.array([[green(tuple(p - q for p, q in zip(a, b))) for b in A] for a in A])
    return c00 - cA0 @ np.linalg.solve(cAA, cA0)


# ---------------------------------------------------------------------------
# 4./5. HSS Table 2 (memory 0, 2, 2-tilde; k <= 4; worst case and opt)
# ---------------------------------------------------------------------------


def saw_sets(d, k):
    """All (A, first two steps straight?) with A = sites 1..k of a k-step SAW from 0,
    one representative per orbit of the hyperoctahedral group (first step +e1, ...)."""
    dirs = directions(d)
    out = []
    seen = set()

    def canon(steps):
        relabel, sign, res = {}, {}, []
        for s in steps:
            ax = next(i for i in range(d) if s[i] != 0)
            sg = s[ax]
            if ax not in relabel:
                relabel[ax] = len(relabel)
                sign[ax] = sg
            res.append((relabel[ax], sg * sign[ax]))
        return tuple(res)

    def rec(path, steps):
        if len(steps) == k:
            c = canon(steps)
            if c in seen:
                return
            seen.add(c)
            straight = (k >= 2 and steps[1] == steps[0])
            out.append((path[1:], straight))
            return
        occ = set(path)
        for s in dirs:
            nxt = tuple(p + q for p, q in zip(path[-1], s))
            if nxt not in occ:
                rec(path + [nxt], steps + [s])

    rec([(0,) * d], [])
    return out


def hss_opt(beta, a, b, d):
    """HSS (2.64)-(2.65): mu >= beta / (a^th b^(1-th)), th solving
    (a/th)^th ((2d-2) b/(1-th))^(1-th) = beta (bisection; LHS decreasing on [th0, 1])."""
    def lhs(th):
        if th <= 0:
            return a ** 0 * ((2 * d - 2) * b)
        if th >= 1:
            return a
        return (a / th) ** th * ((2 * d - 2) * b / (1 - th)) ** (1 - th)
    lo = a / (a + (2 * d - 2) * b)  # maximiser of lhs (value a + (2d-2) b >= beta)
    hi = 1.0
    if lhs(hi) >= beta:
        return beta / a
    for _ in range(200):
        mid = (lo + hi) / 2
        if lhs(mid) >= beta:
            lo = mid
        else:
            hi = mid
    th = hi
    return beta / (a ** th * b ** (1 - th))


def holder_opt(beta, lam_of_p, pmin=1.0001, pmax=1e5):
    """max_p beta * (beta/lam_p)^(1/(p-1)) by golden section on log p."""
    def val(lp):
        p = math.exp(lp)
        lam = lam_of_p(p)
        return beta * (beta / lam) ** (1.0 / (p - 1))
    lo, hi = math.log(pmin), math.log(pmax)
    g = (math.sqrt(5) - 1) / 2
    x1, x2 = hi - g * (hi - lo), lo + g * (hi - lo)
    f1, f2 = val(x1), val(x2)
    for _ in range(60):
        if f1 < f2:
            lo, x1, f1 = x1, x2, f2
            x2 = lo + g * (hi - lo)
            f2 = val(x2)
        else:
            hi, x2, f2 = x2, x1, f1
            x1 = hi - g * (hi - lo)
            f1 = val(x1)
    p = math.exp((lo + hi) / 2)
    return val((lo + hi) / 2), p


def hss_table(d, green, kmax=4, out=print):
    nrw = NRW(green)
    beta0, beta2 = 2 * d, 2 * d - 1
    out(f'd={d}: C(0)={green((0,)*d):.10f}  C2(0,0)={nrw.loop_weights([])[0]:.6f}')
    res = {}
    for k in range(0, kmax + 1):
        sets = saw_sets(d, k) if k > 0 else [([], False)]
        s0 = {True: 0.0, False: 0.0}
        s2 = {True: 0.0, False: 0.0}
        s2t = {True: 0.0, False: 0.0}
        for A, straight in sets:
            c0 = srw_loop(green, A)
            c2, ct = nrw.loop_weights(A)
            s0[straight] = max(s0[straight], c0)
            s2[straight] = max(s2[straight], c2)
            s2t[straight] = max(s2t[straight], max(ct.values()))
        w0 = max(s0.values())
        w2 = max(s2.values())
        w2t = max(s2t.values())
        line = (f'  k={k}: (0,k) {beta0/w0:.6f}   (2,k) {beta2/w2:.6f}   (2e,k) {beta2/w2t:.6f}')
        res[('0', k)] = beta0 / w0
        res[('2', k)] = beta2 / w2
        res[('2e', k)] = beta2 / w2t
        if k >= 2:
            o0 = hss_opt(beta0, s0[True], s0[False], d)
            o2 = hss_opt(beta2, s2[True], s2[False], d)
            o2t = hss_opt(beta2, s2t[True], s2t[False], d)
            h2t, p = holder_opt(beta2, lambda p: s2t[True] ** p + (2 * d - 2) * s2t[False] ** p)
            res[('0opt', k)], res[('2opt', k)], res[('2eopt', k)] = o0, o2, o2t
            res[('2eholder', k)] = h2t
            line += (f'   opt: (0) {o0:.6f} (2) {o2:.6f} (2e) {o2t:.6f}'
                     f'  [Hoelder-NRW (2e) {h2t:.6f} at p={p:.3f}]')
        out(line)
    return res


# ---------------------------------------------------------------------------
# Generalisation: automaton with remembered taboo sets + Hoelder bound
# ---------------------------------------------------------------------------


def build_automaton(d, k, mode):
    """States = canonical step strings of the remembered suffix (first-appearance
    normal form under the hyperoctahedral group).  mode 'window': remember the
    last k steps.  mode 'pt': Poenitz-Tittmann memory (ell + dist <= k).
    Returns states, transitions [(i, j, mult, step_vector)]."""
    def canon(steps):
        relabel, sign, out = {}, {}, []
        for ax, sg in steps:
            if ax not in relabel:
                relabel[ax] = len(relabel)
                sign[ax] = sg
            out.append((relabel[ax], sg * sign[ax]))
        return tuple(out)

    def positions(steps):
        pos = [0] * d
        verts = [tuple(pos)]
        for ax, sg in steps:
            pos[ax] += sg
            verts.append(tuple(pos))
        end = verts[-1]
        return [tuple(a - b for a, b in zip(v, end)) for v in verts]

    init = ()
    index = {init: 0}
    states = [init]
    trans = []
    i = 0
    while i < len(states):
        s = states[i]
        occ = set(positions(s))
        used = len({ax for ax, _ in s})
        moves = [((ax, sg), 1) for ax in range(used) for sg in (1, -1)]
        if used < d:
            moves.append(((used, 1), 2 * (d - used)))
        for (ax, sg), mult in moves:
            e = [0] * d
            e[ax] = sg
            if tuple(e) in occ:
                continue
            new = list(s) + [(ax, sg)]
            if mode == 'window':
                new = new[-k:]
            else:
                while new:
                    verts = positions(new)
                    if len(new) + sum(abs(c) for c in verts[0]) > k:
                        new.pop(0)
                    else:
                        break
            c = canon(new)
            j = index.get(c)
            if j is None:
                j = len(states)
                index[c] = j
                states.append(c)
            trans.append((i, j, mult, tuple(e)))
        i += 1
    return states, trans, positions


def automaton_bound(d, k, mode, green, nrw=None, verbose=True, out=print):
    t0 = time.time()
    states, trans, positions = build_automaton(d, k, mode)
    if nrw is None:
        nrw = NRW(green)
    n = len(states)
    # loop weights per state: taboo set = remembered vertices except the endpoint
    wt = {}
    for i, s in enumerate(states):
        verts = positions(s)
        A = [v for v in verts[:-1]]
        _, ct = nrw.loop_weights(A)
        wt[i] = ct
    src = np.array([t[0] for t in trans])
    dst = np.array([t[1] for t in trans])
    mult = np.array([t[2] for t in trans], dtype=float)
    w = np.array([wt[t[0]][t[3]] for t in trans])
    beta = 2 * d - 1
    t1 = time.time()

    xs = {'x': np.ones(n)}

    def lam(p, iters=20000):
        """Collatz-Wielandt upper bound for rho(T_p): power iteration (warm start),
        then max_s (T_p x)_s / x_s for the final x > 0 (float, margin 1e-12)."""
        vals = mult * w ** p
        x = xs['x'].copy()
        # shift c*I keeps the Perron vector and removes periodicity
        c = 0.5 * float(np.bincount(src, weights=vals, minlength=n).max())
        for _ in range(iters):
            y = np.bincount(src, weights=vals * x[dst], minlength=n) + c * x
            y = y / y.max()
            y = np.maximum(y, 1e-280)
            if np.max(np.abs(y - x) / y) < 1e-13:
                x = y
                break
            x = y
        xs['x'] = x
        y = np.bincount(src, weights=vals * x[dst], minlength=n)
        return float(np.max(y / x)) * (1 + 1e-12)

    # states reachable from root only matter; all are reachable by construction
    worst = beta / w.max()
    best, p = holder_opt(beta, lam)
    if verbose:
        out(f'd={d} mode={mode} k={k}: states={n} transitions={len(trans)} '
            f'weights {t1-t0:.1f}s; worst-case {worst:.6f}; Hoelder bound {best:.6f} '
            f'(p={p:.3f}, lam_1={lam(1.0):.6f}, rho_count={lam(0.0):.6f}) '
            f'[{time.time()-t0:.1f}s]')
    return best, worst, n


def main(argv=None):
    ap = argparse.ArgumentParser()
    ap.add_argument('cmd', choices=['hss', 'auto', 'green'])
    ap.add_argument('--d', type=int, default=3)
    ap.add_argument('--k', default='4', help='k or comma-separated list of k')
    ap.add_argument('--mode', default='window', choices=['window', 'pt'])
    args = ap.parse_args(argv)
    ks = [int(t) for t in str(args.k).split(',')]
    args.k = ks[0]
    if args.cmd == 'green':
        g = SRWGreen(args.d, 6)
        for x in [(0, 0, 0), (1, 0, 0), (1, 1, 0), (1, 1, 1), (2, 0, 0), (2, 1, 0), (3, 0, 0), (5, 0, 0)]:
            print(x, f'{g(x[:args.d] if args.d <= 3 else x + (0,) * (args.d - 3)):.12f}')
        if args.d == 3:
            print('Watson C(0) =', f'{watson_c0_d3():.12f}')
    elif args.cmd == 'hss':
        ds = [args.d] if args.d != 0 else [3, 4, 5, 6]
        for d in ds:
            g = SRWGreen(d, 2 * args.k + 4)
            hss_table(d, g, kmax=args.k)
    else:
        R = 2 * max(ks) + 4
        g = SRWGreen(args.d, R)
        nrw = NRW(g)
        for k in ks:
            automaton_bound(args.d, k, args.mode, g, nrw=nrw)
            sys.stdout.flush()


if __name__ == '__main__':
    main()
