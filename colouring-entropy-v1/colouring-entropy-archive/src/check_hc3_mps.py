#!/usr/bin/env python3
"""Brute-force check of the MPS transfer formulas used in hc3_mps_lower.py.

For a periodic column of length K = 2m and psi(a) = tr(A_{(a0,a1)} ... A_{(a_{K-2},a_{K-1})})
(zero unless every dimer has distinct colours), compare
  psi^T psi        with tr(M_den^m),   M_den = sum_s A_s (x) A_s,
  psi^T Y psi      with tr(M_num^m),   Y = D0 F D1 F D0 built entry by entry,
for random nonnegative A.  Exact integer arithmetic.
"""
import itertools, random
import numpy as np

S = [(a, b) for a in range(3) for b in range(3) if a != b]

def superops(A, D):
    Mden = sum(np.kron(A[i], A[i]) for i in range(6))
    B = {}
    for b0 in range(3):
        for b1 in range(3):
            B[b0, b1] = sum(A[i] for i, s in enumerate(S) if s[0] != b0 and s[1] != b1)
    # state (c, D*D) with c = b_{2t+1} of the previous dimer
    Mnum = np.zeros((3 * D * D, 3 * D * D), dtype=object)
    for c in range(3):
        for cp in range(3):
            blk = sum(np.kron(B[b0, cp], B[b0, cp]) for b0 in range(3) if b0 != c)
            Mnum[c * D * D:(c + 1) * D * D, cp * D * D:(cp + 1) * D * D] = blk
    return Mden, Mnum

def tr_pow(M, m):
    P = np.identity(M.shape[0], dtype=object)
    for _ in range(m):
        P = P.dot(M)
    return sum(P[i, i] for i in range(M.shape[0]))

def brute(A, D, K):
    idx = {s: i for i, s in enumerate(S)}
    cols = list(itertools.product(range(3), repeat=K))
    psi = {}
    for a in cols:
        if all(a[2 * t] != a[2 * t + 1] for t in range(K // 2)):
            P = np.identity(D, dtype=object)
            for t in range(K // 2):
                P = P.dot(A[idx[(a[2 * t], a[2 * t + 1])]])
            psi[a] = sum(P[i, i] for i in range(D))
    norm = sum(v * v for v in psi.values())
    # phi(b) = sum_a F(a,b) psi(a); quad = sum_b D1(b) phi(b)^2
    quad = 0
    for b in cols:
        if not all(b[2 * t + 1] != b[(2 * t + 2) % K] for t in range(K // 2)):
            continue
        phi = sum(v for a, v in psi.items() if all(a[j] != b[j] for j in range(K)))
        quad += phi * phi
    return norm, quad

random.seed(1)
ok = True
for D in (1, 2):
    for K in (2, 4, 6):
        A = [np.array([[random.randint(0, 3) for _ in range(D)] for _ in range(D)], dtype=object) for _ in range(6)]
        Mden, Mnum = superops(A, D)
        n_b, q_b = brute(A, D, K)
        n_t, q_t = tr_pow(Mden, K // 2), tr_pow(Mnum, K // 2)
        good = (n_b == n_t and q_b == q_t)
        ok &= good
        print(f"D={D} K={K}: norm {n_b} vs {n_t}, quad {q_b} vs {q_t}  {'ok' if good else 'MISMATCH'}")
print("ALL OK" if ok else "FAIL")

# --- the column operator Y really counts brick-wall honeycomb tori -------------
def torus_count(K, C):
    """Proper 3-colourings of the brick wall: C columns (C even) of K rows, both periodic."""
    V = [(i, j) for i in range(C) for j in range(K)]
    nb = {v: set() for v in V}
    def add(u, v):
        nb[u].add(v); nb[v].add(u)
    for i in range(C):
        for j in range(K):
            add((i, j), ((i + 1) % C, j))
            if (i % 2 == 0 and j % 2 == 0) or (i % 2 == 1 and j % 2 == 1):
                add((i, j), (i, (j + 1) % K))
    col = {}
    def rec(k):
        if k == len(V):
            return 1
        v = V[k]; tot = 0
        for c in range(3):
            if all(col.get(u) != c for u in nb[v]):
                col[v] = c; tot += rec(k + 1); del col[v]
        return tot
    return rec(0)

def Y_matrix(K):
    cols = list(itertools.product(range(3), repeat=K))
    n = len(cols)
    d0 = np.array([all(a[2*t] != a[2*t+1] for t in range(K//2)) for a in cols], dtype=object)
    d1 = np.array([all(a[2*t+1] != a[(2*t+2) % K] for t in range(K//2)) for a in cols], dtype=object)
    F = np.array([[int(all(a[j] != b[j] for j in range(K))) for b in cols] for a in cols], dtype=object)
    S = (d1[:, None] * F) * d0[None, :]
    return S.T.dot(S)

ok2 = True
for K in (2, 4, 6):
    Y = Y_matrix(K)
    P = np.identity(Y.shape[0], dtype=object)
    for p in (1, 2):
        P = P.dot(Y)
        if K == 6 and p == 2:
            break
        t = sum(P[i, i] for i in range(Y.shape[0]))
        b = torus_count(K, 2 * p)
        ok2 &= (t == b)
        print(f"K={K} C={2*p}: tr(Y^p)={t} brute={b} {'ok' if t == b else 'MISMATCH'}")
print("Y-OK" if ok2 else "Y-FAIL")
