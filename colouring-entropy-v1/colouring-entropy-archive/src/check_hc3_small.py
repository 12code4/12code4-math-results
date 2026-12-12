#!/usr/bin/env python3
"""Independent checks of the honeycomb q=3 decimated transfer matrix (program 2).

1. Brute-force count of proper 3-colourings of small brick-wall honeycomb tori
   (L columns, K rows, vertical bond at (i,j)-(i,j+1) iff i+j even), done by a
   full-row transfer over proper cycle colourings built straight from the graph,
   compared with tr((T_e T_o)^{K/2}) where T_e, T_o are built by explicitly
   summing over the down-site colours (no use of the t = 3 - |{a,b,c}| formula).
2. Perron root of the full-row transfer (two rows) vs Lambda(T_o)^2 from a dense
   eigen-solver, vs the C program's certified interval.
Exact integer arithmetic for the counts; floats only for eigenvalues.
"""
import itertools, subprocess, sys
import numpy as np

def cycle_colourings(L):
    return [c for c in itertools.product(range(3), repeat=L)
            if all(c[i] != c[(i + 1) % L] for i in range(L))]

def full_row_transfer(L, parity):
    """M[c, c'] = 1 iff c' is the next row above c, where vertical bonds join
    (i, j) and (i, j+1) for i + j even; parity = j mod 2 of the lower row."""
    rows = cycle_colourings(L)
    idx = {c: k for k, c in enumerate(rows)}
    sites = [i for i in range(L) if (i + parity) % 2 == 0]
    M = np.zeros((len(rows), len(rows)), dtype=object)
    for a in rows:
        for b in rows:
            if all(a[i] != b[i] for i in sites):
                M[idx[a], idx[b]] = 1
    return rows, M

def decimated(L, parity):
    """T[x, y]: x = colours of the up-sites of row j (sites i = j mod 2),
    y = colours of the up-sites of row j+1, summed over row j+1's down-sites,
    built by brute force over the whole row j+1."""
    n = L // 2
    up_j = [i for i in range(L) if i % 2 == parity]
    up_j1 = [i for i in range(L) if i % 2 == 1 - parity]
    T = np.zeros((3 ** n, 3 ** n), dtype=object)
    enc = lambda t: sum(v * 3 ** k for k, v in enumerate(t))
    for c in cycle_colourings(L):           # row j+1
        y = tuple(c[i] for i in up_j1)
        down = up_j                         # row j+1's down-sites sit over row j's up-sites
        for x in itertools.product(range(3), repeat=n):
            if all(c[down[k]] != x[k] for k in range(n)):
                T[enc(x), enc(y)] += 1
    return T

def torus_count_direct(L, K):
    # rows j = 0..K-1, row j joined to j+1 (mod K) through sites i + j even
    mats = [full_row_transfer(L, j % 2)[1] for j in range(2)]
    P = np.identity(mats[0].shape[0], dtype=object)
    for j in range(K):
        P = P.dot(mats[j % 2])
    return int(np.trace(P))

def torus_count_decimated(L, K):
    # row j's up-sites are i = j mod 2
    Ts = [decimated(L, j % 2) for j in range(2)]
    P = np.identity(Ts[0].shape[0], dtype=object)
    for j in range(K):
        P = P.dot(Ts[j % 2])
    return int(np.trace(P))

def formula_T(n):
    t = lambda a, b, c: 3 - len({a, b, c})
    T = np.zeros((3 ** n, 3 ** n))
    for x in itertools.product(range(3), repeat=n):
        for y in itertools.product(range(3), repeat=n):
            v = 1
            for k in range(n):
                v *= t(x[k], y[k], y[(k + 1) % n])
            T[sum(a * 3 ** i for i, a in enumerate(x)), sum(a * 3 ** i for i, a in enumerate(y))] = v
    return T

if __name__ == "__main__":
    ok = True
    for L, K in [(4, 2), (4, 4), (6, 2), (6, 4), (8, 2), (8, 4)]:
        a, b = torus_count_direct(L, K), torus_count_decimated(L, K)
        print(f"torus L={L} K={K}: direct {a}  decimated {b}  {'OK' if a == b else 'MISMATCH'}")
        ok &= a == b
    # formula vs brute-force decimated matrix (odd-row convention)
    for n in [2, 3, 4]:
        Tb = decimated(2 * n, 1).astype(float)
        Tf = formula_T(n)
        # Tb is indexed (x = up-sites of an odd row at i=1,3,..; y at i=0,2,..):
        # D-site 2k+1 touches y_k (i=2k) and y_{k+1} (i=2k+2): same as formula.
        same = np.array_equal(Tb, Tf)
        print(f"n={n}: formula T == brute-force T: {same}")
        ok &= same
    # Perron roots
    exe = sys.argv[1] if len(sys.argv) > 1 else None
    for n in [3, 4, 5, 6]:
        Tf = formula_T(n)
        lam = max(abs(np.linalg.eigvals(Tf)))
        if n <= 5:  # 50-digit power iteration (numpy's eigvals is only ~1e-14 accurate)
            import mpmath as mp
            mp.mp.dps = 50
            N = Tf.shape[0]
            Mm = mp.matrix([[int(Tf[i, j]) for j in range(N)] for i in range(N)])
            v = mp.matrix([1] * N)
            for _ in range(300):
                u = Mm * v; v = u / max(u)
            u = Mm * v
            lam_mp_lo = min(u[i] / v[i] for i in range(N)); lam_mp_hi = max(u[i] / v[i] for i in range(N))
            assert lam_mp_hi - lam_mp_lo < mp.mpf(10) ** -40
            lam = lam_mp_lo
        if n <= 5:
            rows, M0 = full_row_transfer(2 * n, 0)
            _, M1 = full_row_transfer(2 * n, 1)
            lam_full = max(abs(np.linalg.eigvals(M0.astype(float).dot(M1.astype(float))))) ** 0.5
        else:
            lam_full = lam
        line = f"n={n}: dense Lambda(T)={lam:.15g}  full-row sqrt(Lambda(M0 M1))={lam_full:.15g}"
        if exe:
            out = subprocess.run([exe, str(n), "3000", "1e-15"], capture_output=True, text=True).stdout.split()
            lo, hi = float.fromhex(out[5]), float.fromhex(out[6])
            inside = (lo <= lam <= hi) if n <= 5 else abs(lam - (lo + hi) / 2) < 1e-12 * lam
            line += f"  C interval [{lo:.17g}, {hi:.17g}] contains dense value: {inside}"
            ok &= inside
        ok &= abs(float(lam) - lam_full) < 1e-9 * float(lam)
        print(line)
    print("ALL OK" if ok else "SOME CHECK FAILED")
