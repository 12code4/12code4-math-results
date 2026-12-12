"""Matrix-free Newton-GMRES fixed point of U = x Phi(U) (numpy only)."""
import sys, os, numpy as np
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'window_check'))
from grammar import phi
from analysis import jvp


def gmres(Aop, b, tol=1e-12, m=200):
    n = len(b); beta = np.linalg.norm(b)
    if beta == 0: return np.zeros(n)
    Q = np.zeros((m + 1, n)); H = np.zeros((m + 1, m))
    Q[0] = b / beta
    for k in range(m):
        w = Aop(Q[k])
        for i in range(k + 1):
            H[i, k] = Q[i] @ w; w = w - H[i, k] * Q[i]
        H[k + 1, k] = np.linalg.norm(w)
        e1 = np.zeros(k + 2); e1[0] = beta
        y = np.linalg.lstsq(H[:k + 2, :k + 1], e1, rcond=None)[0]
        res = np.linalg.norm(H[:k + 2, :k + 1] @ y - e1)
        if res < tol * beta or H[k + 1, k] < 1e-300:
            break
        Q[k + 1] = w / H[k + 1, k]
    return Q[:k + 1].T @ y


def fixed_point(S, x, U0=None, plain=50, newton=25, verbose=False):
    T = len(S['types'])
    U = np.zeros(T) if U0 is None else U0.copy()
    for _ in range(plain):
        U = x * phi(S, U)
        if not np.all(np.isfinite(U)) or U.max() > 1e8: return None
    for it in range(newton):
        F = x * phi(S, U) - U
        err = np.max(np.abs(F)) / max(1.0, U.max())
        if verbose: print(f'    newton {it} err {err:.2e}', flush=True)
        if err < 1e-14: return U
        dU = gmres(lambda v: x * jvp(S, U, v) - v, -F)
        U = U + dU
        if not np.all(np.isfinite(U)) or U.min() < -1e-12: return None
    F = x * phi(S, U) - U
    return U if np.max(np.abs(F)) < 1e-12 * max(1, U.max()) else None
