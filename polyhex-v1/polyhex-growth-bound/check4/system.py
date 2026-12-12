"""Numerics (float64) and exact certificate for the check4 grammar.

The system is evaluated through the chain DAG of grammar.build_dag (or the
C builder's output, same format): levels 0..6, edges (src, dst, var), var=-1
meaning weight 1.  Phi_v(x, Y) = x * sum_{end nodes e with var v} P[e].
"""
import numpy as np
from fractions import Fraction


class System:
    def __init__(self, nvars, nnodes, start, edges_by_level, end_node, end_var,
                 root_var=0):
        self.nv = nvars
        self.nn = nnodes
        self.start = np.asarray(start, dtype=np.int64)
        self.levels = [(np.asarray(s, np.int64), np.asarray(d, np.int64), np.asarray(v, np.int64))
                       for (s, d, v) in edges_by_level]
        self.end_node = np.asarray(end_node, np.int64)
        self.end_var = np.asarray(end_var, np.int64)
        self.root_var = root_var

    @classmethod
    def from_grammar(cls, g):
        d = g.dag
        start = [i for i, (ti, lev) in enumerate(d['nodes']) if lev == 0]
        L = max(e[0] for e in d['edges']) + 1 if d['edges'] else 0
        by = [([], [], []) for _ in range(L)]
        for (lev, a, b, v) in d['edges']:
            by[lev][0].append(a); by[lev][1].append(b); by[lev][2].append(v)
        en = [a for a, v in d['ends']]
        ev = [v for a, v in d['ends']]
        return cls(len(g.vlist), len(d['nodes']), start, by, en, ev,
                   root_var=g.var[(0, 0)])

    def n_terms(self):
        return sum(len(s) for s, d, v in self.levels)

    # --- float evaluation -------------------------------------------------
    def phi(self, x, Y, dY=None):
        P = np.zeros(self.nn)
        P[self.start] = 1.0
        dP = np.zeros(self.nn) if dY is not None else None
        Ye = np.append(Y, 1.0)          # index -1 -> weight 1
        if dY is not None:
            dYe = np.append(dY, 0.0)
        for s, d, v in self.levels:
            w = Ye[v]
            P += np.bincount(d, weights=P[s] * w, minlength=self.nn)
            if dY is not None:
                dP += np.bincount(d, weights=dP[s] * w + P[s] * dYe[v], minlength=self.nn)
        # note: P[s] read before the update of level dst nodes; dst level > src level,
        # and bincount builds the full increment before adding, so this is exact.
        out = x * np.bincount(self.end_var, weights=P[self.end_node], minlength=self.nv)
        if dY is None:
            return out
        dout = x * np.bincount(self.end_var, weights=dP[self.end_node], minlength=self.nv)
        return out, dout

    def jac_dense(self, x, Y):
        J = np.zeros((self.nv, self.nv))
        for i in range(self.nv):
            e = np.zeros(self.nv); e[i] = 1.0
            J[:, i] = self.phi(x, Y, e)[1]
        return J

    def fixed_point(self, x, tol=1e-14, maxit=200000, newton=True):
        """Least fixed point (from 0).  Returns (Y, spectral radius) or (None, None)
        if divergence is detected."""
        Y = np.zeros(self.nv)
        for it in range(maxit):
            Yn = self.phi(x, Y)
            if not np.all(np.isfinite(Yn)) or Yn.max() > 1e12:
                return None, None
            if newton and it >= 30 and self.nv <= 3000:
                J = self.jac_dense(x, Yn)
                try:
                    step = np.linalg.solve(np.eye(self.nv) - J, self.phi(x, Yn) - Yn)
                except np.linalg.LinAlgError:
                    return None, None
                if np.any(step < -1e-9 * (1 + Yn)):   # left the monotone regime
                    return None, None
                Y = Yn + step
                for _ in range(50):
                    J = self.jac_dense(x, Y)
                    r = self.phi(x, Y) - Y
                    step = np.linalg.solve(np.eye(self.nv) - J, r)
                    Y = Y + step
                    if np.abs(step).max() <= tol * (1 + np.abs(Y).max()):
                        break
                J = self.jac_dense(x, Y)
                rho = max(abs(np.linalg.eigvals(J)))
                res = np.abs(self.phi(x, Y) - Y).max()
                if rho >= 1 or np.any(Y < 0) or res > 1e-10 * (1 + Y.max()):
                    return None, None
                return Y, rho
            if np.abs(Yn - Y).max() <= tol * (1 + Yn.max()):
                rho = (max(abs(np.linalg.eigvals(self.jac_dense(x, Yn))))
                       if self.nv <= 3000 else None)
                return Yn, rho
            Y = Yn
        return None, None

    def critical(self, lo=1/6.75, hi=1/5.0, verbose=False):
        """1/x* by bisection on existence of the least fixed point with rho<1,
        then refined by secant on (1-rho)^2, which is linear in x near x*."""
        for _ in range(60):
            mid = (lo + hi) / 2
            Y, rho = self.fixed_point(mid)
            if Y is None:
                hi = mid
            else:
                lo = mid
            if hi - lo < 1e-13:
                break
        # refine: sample rho at points below lo
        pts = []
        for h in (4e-7, 2e-7, 1e-7):
            xx = lo - h
            Y, rho = self.fixed_point(xx)
            pts.append((xx, (1 - rho) ** 2))
        (x1, f1), (x2, f2) = pts[-2], pts[-1]
        xs = x2 - f2 * (x2 - x1) / (f2 - f1)
        if verbose:
            print('bisection 1/x in [%.10f, %.10f], secant 1/x* = %.10f'
                  % (1 / hi, 1 / lo, 1 / xs))
        return 1 / xs, (1 / hi, 1 / lo)

    # --- exact integer check ---------------------------------------------
    def check_exact(self, p, q, ynum, K):
        """Exact check of Phi_v(x0, y) <= y_v for all v, with x0 = p/q and
        y_v = ynum[v] / 2^K (positive integers).  Python ints only.
        Level-i node values are stored as P * 2^(K*i) (integers)."""
        ynum = [int(a) for a in ynum]
        assert all(a > 0 for a in ynum)
        lev_of = {}
        P = {}
        for a in self.start.tolist():
            P[a] = 1
            lev_of[a] = 0
        two = 1 << K
        for L, (s, d, v) in enumerate(self.levels):
            for a, b, w in zip(s.tolist(), d.tolist(), v.tolist()):
                pa = P[a]
                assert lev_of[a] == L
                inc = pa * (two if w < 0 else ynum[w])
                P[b] = P.get(b, 0) + inc
                lev_of[b] = L + 1
        # Y_v >= x0 * sum P[e]/2^(K*lev):  p * sum P[e]*2^(K*(Lmax-lev)) * 2^K <= q * ynum * 2^(K*Lmax)
        Lmax = len(self.levels)
        acc = [0] * self.nv
        for e, v in zip(self.end_node.tolist(), self.end_var.tolist()):
            acc[v] += P[e] << (K * (Lmax - lev_of[e]))
        worst = Fraction(0)
        ok = True
        for v in range(self.nv):
            lhs = p * acc[v] * two
            rhs = q * ynum[v] << (K * Lmax)
            if lhs > rhs:
                ok = False
            r = Fraction(lhs, rhs)
            if r > worst:
                worst = r
        return ok, worst

    def make_certificate(self, p, q, x1, K=40, pad=1e-11):
        Y, rho = self.fixed_point(x1)
        assert Y is not None
        ynum = [int(np.ceil(y * (1 + pad) * 2.0 ** K)) + 1 for y in Y]
        return ynum

    # --- series ------------------------------------------------------------
    def series(self, N):
        """Exact coefficients [x^n] Y_v, n <= N (python ints)."""
        Y = [[0] * (N + 1) for _ in range(self.nv)]

        def mul(a, b):
            c = [0] * (N + 1)
            for i, ai in enumerate(a):
                if ai:
                    for j in range(N + 1 - i):
                        if b[j]:
                            c[i + j] += ai * b[j]
            return c
        one = [1] + [0] * N
        for _ in range(N):
            P = {a: one for a in self.start.tolist()}
            for s, d, v in self.levels:
                for a, b, w in zip(s.tolist(), d.tolist(), v.tolist()):
                    inc = P[a] if w < 0 else mul(P[a], Y[w])
                    cur = P.get(b)
                    P[b] = inc if cur is None else [u + w2 for u, w2 in zip(cur, inc)]
            newY = [[0] * (N + 1) for _ in range(self.nv)]
            for e, v in zip(self.end_node.tolist(), self.end_var.tolist()):
                pe = P[e]
                row = newY[v]
                for i in range(N):
                    row[i + 1] += pe[i]
            Y = newY
        return Y
