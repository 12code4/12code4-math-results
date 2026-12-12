#!/usr/bin/env python3
"""Prototype (not certified): square lattice q-colourings on diagonal cylinders.

Decimating one sublattice of Z^2 on the diagonal cylinder (i,j) ~ (i+n, j-n) gives
T(x,y) = prod_k w(x_{k-1}, x_k, y_k, y_{k+1}),  w = q - |{.,.,.,.}|,  x,y in [q]^n,
one step = 2 diagonals = 2n sites.  Same trace argument as for the honeycomb
(columns = anti-diagonals, Y = F F^T) gives
    (Lambda_{n+1}/Lambda_n)^{1/2} <= W <= Lambda_n^{1/(2n)}.
This script only estimates Lambda_n by power iteration (numpy, float64) to compare
convergence with the standard C_m cylinders.
"""
import sys, string
import numpy as np

def make_w(q):
    w = np.zeros((q,) * 4)
    for a in range(q):
        for b in range(q):
            for c in range(q):
                for d in range(q):
                    w[a, b, c, d] = q - len({a, b, c, d})
    return w

def matvec(v, w, n):
    q = w.shape[0]
    L = string.ascii_letters
    # axes: X (x_{n-1}), Y0 (y_0), then positions 0..n-1
    # step 0
    pos = [L[2 + k] for k in range(n)]
    A = np.einsum(f"XaYb,Y{''.join(pos[1:])}->XY a{''.join(pos[1:])}".replace(" ", ""),
                  w, v) if False else None
    # build explicitly: A[X, Y0, x0, y1..] = w[X, x0, Y0, y1] * v[Y0, y1, ...]
    A = np.einsum("XaYb,Yb...->XYab...", w, v)
    for k in range(1, n - 1):
        # A axes: X, Y0, x_0..x_{k-1}, y_k, y_{k+1}, ...
        # contract y_k (axis 2+k) with w[x_{k-1}, x_k, y_k, y_{k+1}]
        A = np.moveaxis(A, [1 + k, 2 + k, 3 + k], [-3, -2, -1])  # x_{k-1}, y_k, y_{k+1} to the end
        A = np.einsum("...abc,adbc->...adc", A, w)              # -> x_{k-1}, x_k, y_{k+1}
        A = np.moveaxis(A, [-3, -2, -1], [1 + k, 2 + k, 3 + k])
    # last face: w(x_{n-2}, x_{n-1}, y_{n-1}, Y0); X must equal x_{n-1}
    # A axes: X, Y0, x_0..x_{n-2}, y_{n-1}
    A = np.moveaxis(A, [0, 1, n, n + 1], [-4, -3, -2, -1])        # ..., X, Y0, x_{n-2}, y_{n-1}
    u = np.einsum("...XYab,aXbY->...aX", A, w)                   # -> ..., x_{n-2}, x_{n-1}
    return u

if __name__ == "__main__":
    q = int(sys.argv[1]) if len(sys.argv) > 1 else 4
    nmax = int(sys.argv[2]) if len(sys.argv) > 2 else 8
    w = make_w(q)
    prev = None
    for n in range(2, nmax + 1):
        v = np.ones((q,) * n)
        lam = 0
        for it in range(400):
            u = matvec(v, w, n)
            r = u / v
            lo, hi = r.min(), r.max()
            v = u / u.max()
            if hi / lo - 1 < 1e-13:
                break
        lam = (lo + hi) / 2
        s = f"n={n} sites/diag  Lambda={lam:.12f}  upper W<={lam ** (1 / (2 * n)):.10f}"
        if prev:
            s += f"  lower W>={(lam / prev) ** 0.5:.10f}"
        print(s, flush=True)
        prev = lam
