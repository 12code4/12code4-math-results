#!/usr/bin/env python3
"""Independent check of the diagonal-cylinder decimation for square-lattice q-colourings.

Builds the torus Z^2 / <(n,-n), (0,2K)> as an explicit graph, counts proper
q-colourings by backtracking, and compares with tr(T^K) for the decimated
matrix T(x,y) = prod_k (q - |{x_{k-1}, x_k, y_k, y_{k+1}}|) built independently
(dense, exact integers).  Also compares Perron roots of the dense T (50-digit
power iteration) with the certified interval of sq_diag.
"""
import itertools, subprocess, sys
import mpmath as mp
import numpy as np

def torus_graph(n, K):
    # vertices: (i, d) with d = i + j in 0..2K-1 and i mod n; (i,j)=(i, d-i).
    # identification (i,j)~(i+n,j-n) keeps d and shifts i by n; (0,2K) shifts d by 2K.
    V = [(i, d) for d in range(2 * K) for i in range(n)]
    idx = {v: k for k, v in enumerate(V)}
    E = set()
    for (i, d) in V:
        # neighbours (i+1, j) -> (i+1, d+1); (i, j+1) -> (i, d+1)
        for (i2, d2) in [((i + 1) % n, (d + 1) % (2 * K)), (i, (d + 1) % (2 * K))]:
            a, b = idx[(i, d)], idx[(i2, d2)]
            if a != b:
                E.add((min(a, b), max(a, b)))
    return len(V), sorted(E)

def count_colourings(nv, E, q):
    adj = [[] for _ in range(nv)]
    for a, b in E:
        adj[a].append(b); adj[b].append(a)
    col = [-1] * nv
    def rec(v):
        if v == nv:
            return 1
        tot = 0
        for c in range(q):
            if all(col[u] != c for u in adj[v] if u < v):
                col[v] = c
                tot += rec(v + 1)
        col[v] = -1
        return tot
    return rec(0)

def dense_T(n, q):
    N = q ** n
    T = [[0] * N for _ in range(N)]
    states = list(itertools.product(range(q), repeat=n))
    for a, x in enumerate(states):
        for b, y in enumerate(states):
            p = 1
            for k in range(n):
                p *= q - len({x[k - 1], x[k], y[k], y[(k + 1) % n]})
                if p == 0:
                    break
            T[a][b] = p
    return np.array(T, dtype=object)

if __name__ == "__main__":
    ok = True
    q = 4
    for n, K in [(2, 1), (2, 2), (3, 1), (3, 2), (4, 1)]:
        nv, E = torus_graph(n, K)
        direct = count_colourings(nv, E, q)
        T = dense_T(n, q)
        P = np.identity(T.shape[0], dtype=object)
        for _ in range(K):
            P = P.dot(T)
        tr = int(np.trace(P))
        print(f"q={q} n={n} K={K}: brute force {direct}  tr(T^K) {tr}  {'OK' if direct == tr else 'MISMATCH'}")
        ok &= direct == tr
    exe = sys.argv[1] if len(sys.argv) > 1 else None
    mp.mp.dps = 50
    for n in [3, 4]:
        T = dense_T(n, q)
        N = T.shape[0]
        M = mp.matrix([[int(T[i, j]) for j in range(N)] for i in range(N)])
        v = mp.matrix([1] * N)
        for _ in range(200):
            u = M * v; v = u / max(u)
        u = M * v
        lo_mp = min(u[i] / v[i] for i in range(N)); hi_mp = max(u[i] / v[i] for i in range(N))
        line = f"n={n}: Perron root {mp.nstr(lo_mp, 25)} (spread {mp.nstr(hi_mp - lo_mp, 3)})"
        if exe:
            out = subprocess.run([exe, str(q), str(n), "3000", "1e-15"], capture_output=True, text=True).stdout.split()
            lo, hi = float.fromhex(out[5]), float.fromhex(out[6])
            inside = lo <= lo_mp and hi_mp <= hi
            line += f"  C interval [{lo!r}, {hi!r}] contains it: {inside}"
            ok &= inside
        print(line)
    print("ALL OK" if ok else "SOME CHECK FAILED")
