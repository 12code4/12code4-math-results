"""Referee's own utilities (written from the definitions; no code from problems/ice-4d read).

quotient_graph(B): Cayley graph of Z^d / Gamma, Gamma = row span of integer basis B (lower triangular HNF),
  one edge {x, x+e_i} per coset x and direction i.  Neighbours found by an exact lattice-membership test
  (solve with Fractions), not by box reduction.
count_eo(n, edges): number of orientations with indeg = deg/2 everywhere (dict DP, edge sweep).
"""
from fractions import Fraction
from itertools import product


def _solve_rational(B, v):
    # solve c B = v (c row vector) exactly; B square integer matrix
    d = len(B)
    # transpose system: B^T c^T = v^T
    M = [[Fraction(B[j][i]) for j in range(d)] + [Fraction(v[i])] for i in range(d)]
    for col in range(d):
        piv = next(r for r in range(col, d) if M[r][col] != 0)
        M[col], M[piv] = M[piv], M[col]
        for r in range(d):
            if r != col and M[r][col] != 0:
                f = M[r][col] / M[col][col]
                M[r] = [a - f * b for a, b in zip(M[r], M[col])]
    return [M[i][d] / M[i][i] for i in range(d)]


def in_lattice(B, v):
    return all(c.denominator == 1 for c in _solve_rational(B, v))


def quotient_graph(B):
    d = len(B)
    diag = [B[i][i] for i in range(d)]
    reps = list(product(*[range(x) for x in diag]))  # valid coset reps for triangular HNF (det = prod diag)
    n = len(reps)
    # check reps are pairwise inequivalent (so they are a full system since n = det)
    def find(x):
        hits = [j for j, y in enumerate(reps) if in_lattice(B, [a - b for a, b in zip(x, y)])]
        assert len(hits) == 1, (x, hits)
        return hits[0]
    for j, y in enumerate(reps):
        assert find(y) == j
    edges = []
    for j, x in enumerate(reps):
        for i in range(d):
            y = list(x); y[i] += 1
            edges.append((j, find(y)))
    return n, edges, reps


def min_l1(B, R=4):
    """smallest l1 norm of a nonzero lattice vector, searching coefficient box |c_i|<=R (enough for tests)"""
    d = len(B)
    best = None
    for c in product(range(-R, R + 1), repeat=d):
        if any(c):
            v = [sum(c[k] * B[k][i] for k in range(d)) for i in range(d)]
            s = sum(abs(t) for t in v)
            best = s if best is None else min(best, s)
    return best


def count_eo(n, edges, order=None):
    deg = [0] * n
    for u, v in edges:
        deg[u] += 1; deg[v] += 1
    assert all(x % 2 == 0 for x in deg)
    if order is None:
        order = greedy_order(n, edges)
    remaining = deg[:]
    # state: tuple of (vertex, indeg) for active vertices, sorted
    states = {(): 1}
    for k in order:
        u, v = edges[k]
        remaining[u] -= 1; remaining[v] -= 1
        new = {}
        for st, c in states.items():
            dct = dict(st)
            for tgt in ((u,), (v,)):
                dd = dict(dct)
                w = tgt[0]
                dd[w] = dd.get(w, 0) + 1
                for x in (u, v):
                    dd.setdefault(x, 0)
                ok = True
                for x in (u, v) if u != v else (u,):
                    h = deg[x] // 2
                    if dd[x] > h or dd[x] + remaining[x] < h:
                        ok = False
                if not ok:
                    continue
                for x in (u, v):
                    if remaining[x] == 0:
                        del dd[x]
                key = tuple(sorted(dd.items()))
                new[key] = new.get(key, 0) + c
        states = new
    assert list(states.keys()) == [()] or not states
    return states.get((), 0)


def count_eo_brute(n, edges):
    import numpy as np
    m = len(edges)
    deg = [0] * n
    for u, v in edges:
        deg[u] += 1; deg[v] += 1
    tot = 0
    # enumerate in chunks
    bits = np.arange(1 << m, dtype=np.int64) if m <= 24 else None
    assert bits is not None
    ind = np.zeros((n, 1 << m), dtype=np.int8)
    for k, (u, v) in enumerate(edges):
        x = ((bits >> k) & 1).astype(np.int8)  # 1: into v, 0: into u
        ind[v] += x
        ind[u] += 1 - x
    ok = np.ones(1 << m, dtype=bool)
    for s in range(n):
        ok &= ind[s] == deg[s] // 2
    return int(ok.sum())


def greedy_order(n, edges):
    """edge order keeping few active vertices: prefer edges whose endpoints are already touched / nearly done"""
    deg = [0] * n
    for u, v in edges:
        deg[u] += 1; deg[v] += 1
    r = [0] * n
    left = set(range(len(edges))); order = []
    while left:
        def key(k):
            u, v = edges[k]
            new = (r[u] == 0) + (r[v] == 0)
            return (new, -(r[u] / deg[u] + r[v] / deg[v]), k)
        k = min(left, key=key)
        left.remove(k); order.append(k)
        for x in edges[k]:
            r[x] += 1
    return order
