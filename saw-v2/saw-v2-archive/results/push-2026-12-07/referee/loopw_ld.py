"""Referee C(ii): memory-2 (NRW) loop weights with taboo set, own implementation.
w(A,b) = sum over NRW walks 0->0 (length>=0) avoiding A, penultimate vertex != b, of z^len.
NRW edge Green function by the Lemma-A closed form (validated separately against brute force),
taboo by first-entrance Schur complement over K = A x (all 2d arrival directions)."""
import numpy as np

class LoopWLD:
    def __init__(self, d, z, Cdict, N):
        self.d, self.z, self.N = d, np.longdouble(1) / np.longdouble(2 * d - 1), N
        self.B = N + 1
        tab = np.full(self.B ** d, np.nan, dtype=np.longdouble)
        for key, v in Cdict.items():
            if sum(key) <= N:
                tab[self._enc(np.array([key]))[0]] = np.longdouble(v)
        self.tab = tab
        # z' and K constant (Lemma A)
        z = self.z
        self.K = z / ((1 - z * z) * (1 + (2 * d - 1) * z * z))
        dv = np.zeros((2 * d, d), dtype=np.int64)
        for i in range(d):
            dv[2 * i, i] = 1; dv[2 * i + 1, i] = -1
        self.dv = dv
        self.neg = np.array([a ^ 1 for a in range(2 * d)])

    def _enc(self, X):
        S = -np.sort(-np.abs(X), axis=-1)
        if (S.sum(axis=-1) > self.N).any():
            raise ValueError('argument outside Green table')
        idx = np.zeros(S.shape[:-1], dtype=np.int64)
        for i in range(self.d):
            idx = idx * self.B + S[..., i]
        return idx

    def C(self, X):
        v = self.tab[self._enc(X)]
        if np.isnan(v).any():
            raise ValueError('missing Green value')
        return v

    def G(self, a, b, X):
        """NRW Green function from state (0, arrived a) to (X, arrived b). a, b int arrays broadcastable to X[...,0]."""
        z, dv = self.z, self.dv
        a = np.broadcast_to(a, X.shape[:-1]); b = np.broadcast_to(b, X.shape[:-1])
        Da, Db = dv[a], dv[b]
        x0 = np.all(X == 0, axis=-1)
        xb = np.all(X == Db, axis=-1)
        loc = ((a == b) & x0).astype(np.longdouble) - z * ((b == self.neg[a]) & xb).astype(np.longdouble)
        loc = loc / (1 - z * z)
        nl = self.C(X - Db) - z * self.C(X) - z * self.C(X - Db + Da) + z * z * self.C(X + Da)
        return loc + self.K * nl

    def weights_batch(self, A):
        """A: int array (Bt, m, d) of taboo sites (nonzero, distinct). Returns (Bt, 2d) array w[s, b]
        (value for steps b into A is meaningless and should be ignored)."""
        d, z, dv = self.d, self.z, self.dv
        nd = 2 * d
        Bt, m, _ = A.shape
        cvec = dv  # first step c lands at site dv[c] with arrival c
        # valid c: dv[c] not in A
        valid = ~np.any(np.all(A[:, None, :, :] == cvec[None, :, None, :], axis=-1), axis=-1)  # (Bt, nd)
        cidx = np.arange(nd)
        # direct term D0[c,a] = G(c, a, 0 - dv[c])
        Xd = np.broadcast_to(-cvec[:, None, :], (nd, nd, d))
        D0 = self.G(cidx[:, None], cidx[None, :], Xd)  # (nd, nd)
        H = np.broadcast_to(D0, (Bt, nd, nd)).copy()
        if m > 0:
            YK = np.repeat(A, nd, axis=1)          # (Bt, nK, d), site index major
            GK = np.tile(cidx, m)                  # (nK,)
            nK = m * nd
            X = YK[:, None, :, :] - YK[:, :, None, :]   # X[s, i, j] = Y_j - Y_i
            M = self.G(GK[:, None], GK[None, :], X)
            Xu = YK[:, None, :, :] - cvec[None, :, None, :]   # (Bt, nd, nK, d): Y_j - c
            U = self.G(cidx[:, None], GK[None, :], Xu)
            Xv = np.broadcast_to(-YK[:, :, None, :], (Bt, nK, nd, d))  # 0 - Y_i
            V = self.G(GK[:, None], cidx[None, :], Xv)
            M64 = M.astype(np.float64)
            X = np.linalg.solve(M64, V.astype(np.float64)).astype(np.longdouble)
            for _ in range(3):   # iterative refinement with extended-precision residual
                R = V - M @ X
                X = X + np.linalg.solve(M64, R.astype(np.float64)).astype(np.longdouble)
            self.last_resid = float(np.abs(V - M @ X).max())
            H -= U @ X
        Hm = H * valid[:, :, None]
        tot = Hm.sum(axis=(1, 2))                    # sum over c, a
        colsum = Hm.sum(axis=1)                      # (Bt, nd): sum over c for each a
        w = 1 + z * (tot[:, None] - colsum[:, self.neg])   # exclude a = -b
        return w
