"""Critical point of a monotone polynomial system T_t = x * F_t(T) (each F_t a sum of
products of T's, possibly the empty product 1).  Rules: list over types of list of
index tuples.  Branch rules (no factor x) supported via 'lin' flag per type:
   lin[t] True  -> T_t = sum of single T's (no x)
   lin[t] False -> T_t = x * sum of products
"""
import numpy as np
import scipy.sparse as sp
import scipy.sparse.linalg as spla

class System:
    def __init__(self, rules, lin=None, maxk=6):
        n = len(rules)
        self.n = n
        self.lin = np.zeros(n, bool) if lin is None else np.array(lin, bool)
        owner, cols = [], [[] for _ in range(maxk)]
        for t, rr in enumerate(rules):
            for idx in rr:
                idx = list(idx)
                assert len(idx) <= maxk
                idx = idx + [n] * (maxk - len(idx))
                owner.append(t)
                for k in range(maxk):
                    cols[k].append(idx[k])
        self.owner = np.array(owner)
        self.cols = np.array(cols)  # maxk x terms
        self.maxk = maxk
        self.xfac = np.where(self.lin[self.owner], 0.0, 1.0)  # whether term carries x

    def terms(self, T):
        T1 = np.append(T, 1.0)
        V = T1[self.cols]  # maxk x terms
        return V

    def G(self, x, T):
        V = self.terms(T)
        w = V.prod(axis=0) * np.where(self.xfac > 0, x, 1.0)
        return np.bincount(self.owner, weights=w, minlength=self.n)

    def J(self, x, T):
        V = self.terms(T)
        coef = np.where(self.xfac > 0, x, 1.0)
        rows, cs, vals = [], [], []
        for k in range(self.maxk):
            others = np.ones(V.shape[1])
            for j in range(self.maxk):
                if j != k:
                    others = others * V[j]
            mask = self.cols[k] < self.n
            rows.append(self.owner[mask]); cs.append(self.cols[k][mask]); vals.append((coef * others)[mask])
        return sp.csr_matrix((np.concatenate(vals), (np.concatenate(rows), np.concatenate(cs))), shape=(self.n, self.n))

    def lfp(self, x, T0=None, tol=1e-13, maxit=200):
        T = np.zeros(self.n) if T0 is None else T0.copy()
        # a few plain iterations first (handles linear-only start)
        for _ in range(50):
            T = self.G(x, T)
        for it in range(maxit):
            Jm = self.J(x, T)
            r = self.G(x, T) - T
            try:
                d = spla.spsolve((sp.identity(self.n, format='csr') - Jm).tocsc(), r)
            except Exception:
                return None
            if not np.all(np.isfinite(d)):
                return None
            T = T + d
            if T.max() > 1e8 or np.any(T < -1e-9):
                return None
            if np.max(np.abs(d)) < tol * max(1.0, T.max()):
                return T
        return None

    def specrad(self, x, T):
        Jm = self.J(x, T)
        try:
            v = spla.eigs(Jm, k=1, which='LM', return_eigenvectors=False, maxiter=5000, tol=1e-12)
            return abs(v[0])
        except Exception:
            # power iteration fallback
            u = np.ones(self.n)
            for _ in range(20000):
                u2 = Jm @ u
                lam = np.linalg.norm(u2) / np.linalg.norm(u)
                u = u2 / np.linalg.norm(u2)
            return lam

    def critical(self, lo=1/12.3, hi=1/3.0, reltol=1e-10, verbose=False):
        Tlo = None
        while hi - lo > reltol * lo:
            mid = (lo + hi) / 2
            T = self.lfp(mid, Tlo)
            ok = T is not None and self.specrad(mid, T) < 1
            if ok:
                lo, Tlo = mid, T
            else:
                hi = mid
            if verbose:
                print(f"  x={mid:.12f} ({1/mid:.9f}) ok={ok}", flush=True)
        return lo, hi, Tlo
