"""Float estimate of growth(a_N1) = 1/x_c, x_c = sup{x : U = x Phi(U) has a nonnegative solution}.
Matrix-free: Newton steps solved by restarted GMRES with Jacobian-vector products (forward
mode through the 2x2 product formula).  Bisection on x with the Newton existence test.
Cross-check: Perron root rho of x*DPhi(U(x)) by power iteration (JVP) at points below x_c,
fit (1-rho)^2 ~ c (x_c - x) (square-root singularity assumed)."""
import os
os.environ.setdefault('OMP_NUM_THREADS', '1'); os.environ.setdefault('OPENBLAS_NUM_THREADS', '1')
import sys, time
import numpy as np
from n1gram import N1, Structure


def gmres(Av, b, x0=None, tol=1e-13, restart=60, maxit=400):
    n = len(b)
    x = np.zeros(n) if x0 is None else x0.copy()
    bn = np.linalg.norm(b)
    if bn == 0:
        return x, 0
    tot = 0
    while tot < maxit:
        r = b - Av(x)
        beta = np.linalg.norm(r)
        if beta <= tol * bn:
            return x, tot
        restart = min(restart, n)
        V = np.zeros((restart + 1, n)); H = np.zeros((restart + 1, restart))
        V[0] = r / beta
        g = np.zeros(restart + 1); g[0] = beta
        cs = np.zeros(restart); sn = np.zeros(restart)
        k_used = 0
        for k in range(restart):
            w = Av(V[k]); tot += 1
            for j in range(k + 1):
                H[j, k] = w @ V[j]; w -= H[j, k] * V[j]
            for j in range(k + 1):   # reorthogonalize
                h = w @ V[j]; H[j, k] += h; w -= h * V[j]
            H[k + 1, k] = np.linalg.norm(w)
            brk = H[k + 1, k] <= 1e-14 * np.linalg.norm(H[:k + 2, k])
            if not brk:
                V[k + 1] = w / H[k + 1, k]
            for j in range(k):
                t = cs[j] * H[j, k] + sn[j] * H[j + 1, k]
                H[j + 1, k] = -sn[j] * H[j, k] + cs[j] * H[j + 1, k]; H[j, k] = t
            den = np.hypot(H[k, k], H[k + 1, k])
            cs[k] = H[k, k] / den; sn[k] = H[k + 1, k] / den
            H[k, k] = den; H[k + 1, k] = 0
            g[k + 1] = -sn[k] * g[k]; g[k] = cs[k] * g[k]
            k_used = k + 1
            if abs(g[k + 1]) <= tol * bn or brk or k + 1 >= n:
                break
        y = np.linalg.solve(np.triu(H[:k_used, :k_used]), g[:k_used])
        x = x + V[:k_used].T @ y
    return x, tot


def newton(St, x, U0, tol=1e-12, itmax=40):
    U = U0.copy()
    for it in range(itmax):
        Phi = St.phi(U)
        R = x * Phi - U
        if np.all(U > 0) and np.max(np.abs(R) / U) < tol:
            return True, U, it
        A = lambda v: v - x * St.phi_jvp(U, v)[1]
        dU, _ = gmres(A, R, tol=1e-10, maxit=200)
        U = U + dU
        if not np.all(np.isfinite(U)) or np.min(U) < 0 or np.max(U) > 1e8:
            return False, U, it
    return False, U, itmax


def perron(St, x, U, iters=4000):
    v = np.ones(St.nt)
    lam = 0
    for i in range(iters):
        w = x * St.phi_jvp(U, v)[1]
        lam_new = np.linalg.norm(w) / np.linalg.norm(v)
        v = w / np.linalg.norm(w)
        if i > 50 and abs(lam_new - lam) < 1e-14:
            break
        lam = lam_new
    w = x * St.phi_jvp(U, v)[1]
    pos = v > 1e-200 * v.max()
    return lam_new, np.min(w[pos] / v[pos]), np.max(w[pos] / v[pos])


def main(d, ginv_lo, ginv_hi):
    t0 = time.time()
    St = Structure(N1(d))
    nt = St.nt
    print(f"d={d}: types={nt} keys={St.nkeys} entries={St.E} ({time.time()-t0:.1f}s)", flush=True)
    lo, hi = 1 / ginv_hi, 1 / ginv_lo
    ok, Ulo, it = newton(St, lo, np.zeros(nt))
    assert ok, "lo not below x_c"
    okh, _, _ = newton(St, hi, Ulo)
    assert not okh, "hi not above x_c"
    a, b = lo, hi
    while b - a > 2e-12 * a:
        m = 0.5 * (a + b)
        ok, Um, it = newton(St, m, Ulo)
        if ok:
            a, Ulo = m, Um
        else:
            b = m
    print(f"d={d} bisection (matrix-free Newton existence test, rel. residual<1e-12): x_c in [{a:.13f}, {b:.13f}]  "
          f"growth 1/x_c in [{1/b:.9f}, {1/a:.9f}] ({time.time()-t0:.1f}s)", flush=True)
    np.save(f'/tmp/n1c/U_d{d}.npy', Ulo)
    with open(f'/tmp/n1c/xc_d{d}.txt', 'w') as f:
        f.write(repr(a))
    xc = a
    pts = []
    Ucur = np.zeros(nt)
    for delta in [1e-3, 5e-4, 2.5e-4, 1.25e-4, 6.25e-5]:
        x = xc * (1 - delta)
        ok, Ucur, it = newton(St, x, Ucur)
        assert ok
        rho, cwl, cwh = perron(St, x, Ucur)
        pts.append((x, rho))
        print(f"  x={x:.12f} rho={rho:.12f} (CW bounds {cwl:.10f}, {cwh:.10f})", flush=True)
    X = np.array([p[0] for p in pts]); Y = np.array([(1 - p[1]) ** 2 for p in pts])
    c = np.polyfit(X, Y, 2)
    rr = [r.real for r in np.roots(c) if abs(r.imag) < 1e-12 and abs(r.real - xc) < 1e-3]
    c1 = np.polyfit(X[-3:], Y[-3:], 1)
    print(f"d={d} sqrt-fit: quadratic root(s) {rr} -> growth {[1/r for r in rr]}; linear fit (last 3) "
          f"x_c={-c1[1]/c1[0]:.12f} growth {-c1[0]/c1[1]:.9f}", flush=True)
    # monotone iteration sanity at x_c(1 -+ 1e-3)
    for f in [1 - 1e-3, 1 + 1e-3]:
        U = np.zeros(nt); res = None
        for h in range(20000):
            Un = f * xc * St.phi(U)
            if np.max(Un) > 1e8:
                res = ('diverged', h); break
            if np.max(np.abs(Un - U) / np.maximum(Un, 1e-300)) < 1e-15:
                res = ('converged', h); break
            U = Un
        print(f"  plain iteration at x=x_c*{f}: {res if res else ('undecided', 20000)}", flush=True)
    print(f"total {time.time()-t0:.1f}s", flush=True)


if __name__ == '__main__':
    main(int(sys.argv[1]), float(sys.argv[2]), float(sys.argv[3]))
