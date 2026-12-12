"""Referee: per-d exact Collatz-Wielandt certificates for Theorem D's right side,
using the referee's own k=12 automaton (auto.py). x from float power iteration,
then x_int = ceil(2^48 * v/max v) >= 1 and an exact integer check  Dn*(M x) <= N*x."""
import sys, time, pickle
import numpy as np
from fractions import Fraction as Fr
from auto import build

PKL = '/tmp/claude-0/-home-user-math-lab/57028dd2-d24f-55a7-b89b-7cf894a4973e/scratchpad/k12.pkl'
COEF = [-1, -1, -3, -16, -102, -729, 35699]   # 2d + sum COEF[i] t^i, t = 1/(2d)
def rhs(d):
    t = Fr(1, 2 * d)
    return 2 * d + sum(c * t ** i for i, c in enumerate(COEF))

def matrix(d, sym):
    if sym is not None and d >= 6:
        f, u, r, c = sym['f'], np.array(sym['u'], dtype=np.int64), sym['r'], sym['c']
        n = len(f); has = np.ones(n, bool)
    else:
        st, u, f, r, c = build(12, dcap=d)
        n = len(st); f = np.array(f); u = np.array(u, dtype=np.int64)
        r = np.array(r, dtype=np.int64); c = np.array(c, dtype=np.int64); has = f >= 0
    rows = np.concatenate([r, np.nonzero(has)[0]])
    cols = np.concatenate([c, f[has]])
    w = np.concatenate([np.ones(len(r), np.int64), (2 * d - 2 * u[has]).astype(np.int64)])
    assert (w >= 0).all()
    return n, rows, cols, w

def certify(d, sym, iters=6000, v0=None):
    n, rows, cols, w = matrix(d, sym)
    wf = w.astype(float)
    v = np.ones(n) if v0 is None or len(v0) != n else v0.copy()
    for i in range(iters):
        y = np.bincount(rows, weights=wf * v[cols], minlength=n)
        if i % 50 == 0:
            p = v > 0; rr = y[p] / v[p]
            if rr.max() - rr.min() < 1e-12 * rr.max(): break
        v = y / y.max()
    global LASTV, NIT
    LASTV, NIT = v, i
    y = np.bincount(rows, weights=wf * v[cols], minlength=n)
    pos = v > 1e-300
    rho_hi = (y[pos] / v[pos]).max(); rho_lo = (y[pos] / v[pos]).min()
    x = np.ceil(v / v.max() * 2.0 ** 48).astype(np.int64)
    x = np.maximum(x, 1)
    Mx = np.zeros(n, np.int64)
    np.add.at(Mx, rows, w * x[cols])         # exact: < 2^62
    L = rhs(d); N, D = L.numerator, L.denominator
    lhs = Mx.astype(object) * D; rhs_ = x.astype(object) * N
    ok = bool((lhs <= rhs_).all())
    worst = float(max((Mx / x)))
    return n, ok, rho_lo, rho_hi, worst, float(L)

if __name__ == "__main__":
    sym = pickle.load(open(PKL, 'rb'))
    ds = [int(a) for a in sys.argv[1:]] or list(range(4, 32))
    for d in ds:
        t = time.time()
        n, ok, lo, hi, worst, L = certify(d, sym if d >= 6 else None, v0=globals().get('LASTV'))
        print(f"d={d:3d} states={n} CW_ok={ok}  rho12 in [{lo:.12f},{hi:.12f}]  max(Mx/x)={worst:.12f}  RHS={L:.12f}  margin={L-worst:.3e}  it={NIT} ({time.time()-t:.0f}s)", flush=True)
