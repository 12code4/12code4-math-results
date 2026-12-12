"""Float estimate of growth(a_N) = 1/x_c, x_c = sup{x : U = x Phi(U) has a nonnegative solution}.
Bisection on x; test = Newton (dense Jacobian from a reverse pass over the DP DAG)
converges to a nonnegative fixed point with small residual.  Cross-check: square-root fit
of (1 - rho(x J))^2 below x_c."""
import os
os.environ.setdefault('OMP_NUM_THREADS', '2'); os.environ.setdefault('OPENBLAS_NUM_THREADS', '2')
import sys, time, pickle
import numpy as np
from ngram import NGrammar, to_np, eval_float


def build(d, cache=True):
    fn = f'/tmp/wnc/dag{d}.pkl'
    if cache and os.path.exists(fn):
        with open(fn, 'rb') as f:
            return pickle.load(f)
    G = NGrammar(d)
    roots = G.root_types()
    order, index = G.closure(roots)
    dag = G.build_dag(order, index)
    # node -> type id
    ntype = np.full(dag['nnodes'], -1, dtype=np.int64)
    # recover from layers: each src belongs to the type whose start chain reaches it;
    # simpler: propagate from starts
    to_np(dag, np)
    ntype[dag['start_np']] = np.arange(len(order))
    ntype[0] = -1
    for r in sorted(dag['layers'], reverse=True):
        src, dst, ct = dag['np'][r]
        ok = dst != 0
        ntype[dst[ok]] = ntype[src[ok]]
    dag['ntype'] = ntype
    out = dict(d=d, order=order, index=index, roots=[index[T] for T in roots], dag=dag)
    if cache:
        os.makedirs('/tmp/wnc', exist_ok=True)
        with open(fn, 'wb') as f:
            pickle.dump(out, f)
    return out


def phi_and_jac(dag, U, nt):
    nn = dag['nnodes']
    val = np.zeros(nn); val[0] = 1.0
    layers = sorted(r for r in dag['layers'] if r > 0)
    for r in layers:
        src, dst, ct = dag['np'][r]
        val += np.bincount(src, weights=U[ct] * val[dst], minlength=nn)
    start = dag['start_np']
    Phi = val[start]
    adj = np.zeros(nn)
    adj[start] = 1.0
    adj[0] = 0.0
    J = np.zeros(nt * nt)
    ntype = dag['ntype']
    for r in reversed(layers):
        src, dst, ct = dag['np'][r]
        a = adj[src]
        J += np.bincount(ntype[src] * nt + ct, weights=a * val[dst], minlength=nt * nt)
        adj += np.bincount(dst, weights=a * U[ct], minlength=nn)
    return Phi, J.reshape(nt, nt)


def newton(dag, x, U0, nt, tol=1e-12, itmax=80):
    U = U0.copy()
    for it in range(itmax):
        Phi, J = phi_and_jac(dag, U, nt)
        R = x * Phi - U
        res = np.max(np.abs(R) / np.maximum(U, 1e-300)) if np.all(U > 0) else np.inf
        if res < tol and np.all(U > 0):
            return True, U, J, it
        try:
            dU = np.linalg.solve(np.eye(nt) - x * J, R)
        except np.linalg.LinAlgError:
            return False, U, J, it
        U = U + dU
        if not np.all(np.isfinite(U)) or np.min(U) < 0 or np.max(U) > 1e8:
            return False, U, J, it
    return False, U, J, itmax


def iterate(dag, x, nt, H):
    U = np.zeros(nt)
    for h in range(H):
        Unew = x * eval_float(dag, U, np)
        if np.max(Unew) > 1e8:
            return False, h
        if np.max(np.abs(Unew - U) / np.maximum(Unew, 1e-300)) < 1e-15:
            return True, h
        U = Unew
    return None, H


def perron(M, iters=20000):
    v = np.ones(M.shape[0])
    lam = 0
    for i in range(iters):
        w = M @ v
        lam_new = np.linalg.norm(w) / np.linalg.norm(v)
        v = w / np.linalg.norm(w)
        if i > 50 and abs(lam_new - lam) < 1e-15:
            break
        lam = lam_new
    # Collatz-Wielandt bounds
    w = M @ v
    pos = v > 1e-200
    return lam_new, np.min(w[pos] / v[pos]), np.max(w[pos] / v[pos])


def main(d, lo, hi):
    t0 = time.time()
    B = build(d)
    dag = B['dag']; nt = len(B['order'])
    print(f"d={d}: types={nt} nodes={dag['nnodes']} edges={sum(len(v[0]) for v in dag['layers'].values())} ({time.time()-t0:.1f}s)", flush=True)
    # coarse bracket check by plain iteration
    U = np.zeros(nt)
    ok, U, J, it = newton(dag, lo, U, nt)
    assert ok, "lo not below x_c"
    Ulo = U
    a, b = lo, hi
    okb, _, _, _ = newton(dag, hi, Ulo, nt)
    assert not okb, "hi not above x_c"
    while b - a > 1e-12 * a:
        m = 0.5 * (a + b)
        ok, Um, J, it = newton(dag, m, Ulo, nt)
        if ok:
            a, Ulo = m, Um
        else:
            b = m
    print(f"d={d} bisection (Newton existence test, residual<=1e-12): x_c in [{a:.13f}, {b:.13f}]  growth 1/x_c in [{1/b:.9f}, {1/a:.9f}] ({time.time()-t0:.1f}s)", flush=True)
    xc = a
    # rho fit
    pts = []
    Ucur = np.zeros(nt)
    for delta in [1e-3, 5e-4, 2.5e-4, 1.25e-4, 6.25e-5]:
        x = xc * (1 - delta)
        ok, Ucur, J, it = newton(dag, x, Ucur if Ucur.any() else np.zeros(nt), nt)
        assert ok
        Phi, J = phi_and_jac(dag, Ucur, nt)
        rho, lo_cw, hi_cw = perron(x * J)
        pts.append((x, rho))
        print(f"  x={x:.12f} rho={rho:.12f} (CW bounds {lo_cw:.10f}, {hi_cw:.10f})", flush=True)
    X = np.array([p[0] for p in pts]); Y = np.array([(1 - p[1]) ** 2 for p in pts])
    c = np.polyfit(X, Y, 2)
    roots = np.roots(c)
    rr = [r.real for r in roots if abs(r.imag) < 1e-12 and abs(r.real - xc) < 1e-3]
    c1 = np.polyfit(X[-3:], Y[-3:], 1)
    print(f"d={d} sqrt-fit: quadratic fit root(s) {rr} -> growth {[1/r for r in rr]}; linear fit (last 3) x_c={-c1[1]/c1[0]:.12f} growth {-c1[0]/c1[1]:.9f}", flush=True)
    # plain iteration sanity (slow near x_c): below and above by 1e-3
    for f in [1 - 1e-3, 1 + 1e-3]:
        r, h = iterate(dag, xc * f, nt, 20000)
        print(f"  plain iteration at x={xc*f:.10f}: {'converged' if r else ('diverged' if r is False else 'undecided')} after {h} steps", flush=True)
    print(f"total {time.time()-t0:.1f}s")


if __name__ == '__main__':
    main(int(sys.argv[1]), float(sys.argv[2]), float(sys.argv[3]))
