"""Brute-force check of the honeycomb decimated transfer for q colours (any q):
tori Z_L x Z_K (brick wall), count == tr((T T P)^{K/2}), P the cyclic shift."""
import itertools, sys
import numpy as np

def count(nv, edges, q):
    adj = [[] for _ in range(nv)]
    for a, b in edges:
        if a > b: a, b = b, a
        adj[b].append(a)
    col = [0] * nv
    def rec(i):
        if i == nv: return 1
        s = 0
        for c in range(q):
            if all(col[k] != c for k in adj[i]):
                col[i] = c; s += rec(i + 1)
        return s
    return rec(0)

def torus(L, K):
    idx = lambda i, j: (j % K) * L + (i % L)
    E = []
    for j in range(K):
        for i in range(L):
            E.append((idx(i, j), idx(i + 1, j)))
            if (i + j) % 2 == 0: E.append((idx(i, j), idx(i, j + 1)))
    return L * K, E

def T(n, q):
    S = list(itertools.product(range(q), repeat=n))
    M = np.zeros((len(S),) * 2, dtype=object)
    for a, x in enumerate(S):
        for b, y in enumerate(S):
            w = 1
            for k in range(n): w *= q - len({x[k], y[k], y[(k + 1) % n]})
            M[a, b] = w
    Pm = np.zeros(M.shape, dtype=object)
    for a, x in enumerate(S): Pm[a, S.index(x[1:] + x[:1])] = 1
    return M, Pm

ok = True
for q in (4, 5):
    for n, K in ([(2, 2), (2, 4), (3, 2)] if q == 4 else [(2, 2), (3, 2)]):
        nv, E = torus(2 * n, K)
        bf = count(nv, E, q)
        M, Pm = T(n, q)
        tr = np.trace(np.linalg.matrix_power(M.dot(M).dot(Pm), K // 2))
        print(f"q={q} L={2*n} K={K} brute={bf} trace={tr}")
        ok &= bf == tr
print("ALL OK" if ok else "MISMATCH")
