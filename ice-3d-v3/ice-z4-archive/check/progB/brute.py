#!/usr/bin/env python3
"""Brute-force T for tiny sections (independent graph construction via lattice
membership, not the box-reduction used in progB/plan.py).

usage: brute.py dim a b c [d e f] --tout T.npy
T[a_index, b_index] with index = sum_s bit_s * 2^(n-1-s).
"""
import sys, itertools, argparse
import numpy as np

def basis(L, dim):
    if dim == 3:
        a, b, c, d, e, f = L
        return [(a, 0, 0), (b, c, 0), (d, e, f)]
    a, b, c = L
    return [(a, 0), (b, c)]

def in_lattice(v, B, dim):
    # lower-triangular basis rows: solve from the last coordinate
    coeffs = [0]*dim
    v = list(v)
    for i in reversed(range(dim)):
        piv = B[i][i]
        if v[i] % piv: return False
        k = v[i] // piv
        for j in range(dim): v[j] -= k*B[i][j]
    return all(x == 0 for x in v)

def build(L, dim):
    B = basis(L, dim)
    if dim == 3:
        a, c, f = L[0], L[2], L[5]
        pts = [(x, y, z) for z in range(f) for y in range(c) for x in range(a)]
    else:
        a, c = L[0], L[2]
        pts = [(x, y) for y in range(c) for x in range(a)]
    idx = {p: i for i, p in enumerate(pts)}
    assert all(idx[p] == (p[0] + a*(p[1] + (c*p[2] if dim == 3 else 0))) for p in pts)
    E = []
    for p in pts:
        for i in range(dim):
            q = tuple(p[j] + (j == i) for j in range(dim))
            hits = [r for r in pts if in_lattice(tuple(q[j]-r[j] for j in range(dim)), B, dim)]
            assert len(hits) == 1
            s, t = idx[p], idx[hits[0]]
            assert s != t
            E.append((s, t))
    return len(pts), E

def brute_T(n, E, dim):
    m = len(E)
    assert m <= 26
    S = np.array([e[0] for e in E]); Tt = np.array([e[1] for e in E])
    counts = np.zeros(3**n, dtype=np.int64)
    pw3 = 3**np.arange(n, dtype=np.int64)
    chunk = 1 << 20
    for start in range(0, 1 << m, chunk):
        o = np.arange(start, min(start+chunk, 1 << m), dtype=np.int64)
        indeg = np.zeros((len(o), n), dtype=np.int8)
        for j in range(m):
            bit = ((o >> j) & 1).astype(np.int8)
            indeg[:, Tt[j]] += bit          # bit 1: s -> t
            indeg[:, S[j]] += 1 - bit       # bit 0: t -> s
        x = indeg.astype(np.int64) - (dim - 1)   # must be in {0,1,2}
        ok = np.all((x >= 0) & (x <= 2), axis=1)
        code = (x[ok] * pw3).sum(axis=1)
        counts += np.bincount(code, minlength=3**n)
    N = 1 << n
    T = np.zeros((N, N), dtype=np.int64)
    bits = ((np.arange(N)[:, None] >> (n-1-np.arange(n))[None, :]) & 1)
    for ia in range(N):
        x = 1 - bits[ia][None, :] + bits      # indeg - (dim-1) = 1 - a + b
        code = (x * pw3).sum(axis=1)
        T[ia, :] = counts[code]
    return T

if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("dim", type=int); ap.add_argument("L", type=int, nargs="+")
    ap.add_argument("--tout", required=True)
    a = ap.parse_args()
    n, E = build(tuple(a.L), a.dim)
    T = brute_T(n, E, a.dim)
    np.save(a.tout, T)
    print(f"n={n} edges={len(E)} total={T.sum()} nnz={np.count_nonzero(T)}")
