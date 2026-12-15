"""Referee's own exact evaluation of w(b) = sum_a T(a,b) v(a)  (numpy counter sweep, residues).

T(a,b) = #orientations of the layer graph with in-degree H - a_s + b_s at every site (H = deg/2).
Per site counter k_s = a_s + #(processed edges oriented into s); after all D edges, k_s = H + b_s.
Feasible window after r processed edges: [max(0, H-(D-r)), min(1+r, H+1)].
Arithmetic: residues mod 2^64 (uint64 wrap) or mod a prime p < 2^63 (values kept < p).
Index convention: state index = sum_s bit_s 2^(n-1-s)  (site 0 = most significant), i.e. C-order axes.
"""
import numpy as np


def window(r, D, H):
    return max(0, H - (D - r)), min(1 + r, H + 1)


def sweep(v, n, E, order, D, H, mod=None, Bfix=None):
    """v: uint64 array of length 2^n (already reduced mod `mod` if mod is not None).
    Bfix: dict site -> required b bit (slices the output).  Returns uint64 ndarray with one axis per site
    (axis size 2, or 1 for fixed sites), entries = w(b) mod 2^64 or mod p."""
    Bfix = Bfix or {}
    r = [0] * n
    lo = [0] * n; hi = [1] * n
    X = v.reshape((2,) * n)
    for k in order:
        u, w = E[k]
        assert u != w
        nr = {u: r[u] + 1, w: r[w] + 1}
        nlo, nhi = {}, {}
        for x in (u, w):
            a, b = window(nr[x], D, H)
            if nr[x] == D and x in Bfix:
                a = b = H + Bfix[x]
            nlo[x], nhi[x] = a, b
        shape = list(X.shape)
        for x in (u, w):
            shape[x] = nhi[x] - nlo[x] + 1
        Y = np.zeros(shape, dtype=np.uint64)
        for into in (u, w):
            io = [slice(None)] * n; inn = [slice(None)] * n
            ok = True
            for x in (u, w):
                dlt = 1 if x == into else 0
                kmin = max(lo[x], nlo[x] - dlt); kmax = min(hi[x], nhi[x] - dlt)
                if kmin > kmax:
                    ok = False; break
                io[x] = slice(kmin - lo[x], kmax - lo[x] + 1)
                inn[x] = slice(kmin + dlt - nlo[x], kmax + dlt - nlo[x] + 1)
            if not ok:
                continue
            yv = Y[tuple(inn)]
            np.add(yv, X[tuple(io)], out=yv)
        if mod is not None:
            np.subtract(Y, np.uint64(mod), out=Y, where=Y >= np.uint64(mod))
        del X
        X = Y
        for x in (u, w):
            r[x] = nr[x]; lo[x] = nlo[x]; hi[x] = nhi[x]
    assert all(x == D for x in r)
    return X


def full_w(v, n, E, order, D, H, mod=None, Bsites=()):
    """Run all 2^|B| slices, assemble the length-2^n residue vector of w."""
    out = np.zeros(1 << n, dtype=np.uint64)
    outnd = out.reshape((2,) * n)
    Bsites = list(Bsites)
    for pat in range(1 << len(Bsites)):
        Bfix = {s: (pat >> i) & 1 for i, s in enumerate(Bsites)}
        Xr = sweep(v, n, E, order, D, H, mod, Bfix)
        idx = [slice(None)] * n
        for s, bit in Bfix.items():
            idx[s] = slice(bit, bit + 1)
        outnd[tuple(idx)] = Xr
    return out
