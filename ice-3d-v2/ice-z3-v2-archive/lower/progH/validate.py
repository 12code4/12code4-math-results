#!/usr/bin/env python3
"""Validation of the sweep code (ice.cpp) against independent brute force.
1. Dense T by direct enumeration of all in-plane orientations of one layer (numpy).
2. Dense T from the sweep (./ice dense ...).
3. tr(T^N) vs a direct backtracking count (./brute3d) of the P x Q x N slab, periodic z.
4. Symmetry of T, A(P,Q) ~ A(Q,P) relabeling.
"""
import itertools, subprocess, sys, time
import numpy as np

HERE = '/home/user/checker'


def layer_edges(P, Q, xb, yb):
    """site index s = x + P*y. Returns list of (u, v) with v=-1 for dangling half-edges."""
    s = lambda x, y: x + P * y
    E = []
    for y in range(Q):
        for x in range(P):
            if x + 1 < P: E.append((s(x, y), s(x + 1, y)))
            if y + 1 < Q: E.append((s(x, y), s(x, y + 1)))
    if xb == 'per':
        assert P >= 2
        for y in range(Q): E.append((s(P - 1, y), s(0, y)))
    else:
        for y in range(Q): E.append((s(0, y), -1)); E.append((s(P - 1, y), -1))
    if yb == 'per':
        assert Q >= 2
        for x in range(P): E.append((s(x, Q - 1), s(x, 0)))
    else:
        for x in range(P): E.append((s(x, 0), -1)); E.append((s(x, Q - 1), -1))
    return E


def brute_T(P, Q, xb, yb):
    n = P * Q
    E = layer_edges(P, Q, xb, yb)
    m = len(E)
    T = np.zeros((2 ** n, 2 ** n), dtype=np.int64)
    sig = np.arange(2 ** m, dtype=np.int64)
    indeg = np.zeros((n, 2 ** m), dtype=np.int64)
    for i, (u, v) in enumerate(E):
        bit = (sig >> i) & 1          # 1: edge points into u ; 0: into v (or out of u)
        indeg[u] += bit
        if v >= 0: indeg[v] += 1 - bit
    good = np.all((indeg >= 1) & (indeg <= 3), axis=0)
    D = indeg[:, good].T              # rows: in-plane in-degree vectors of valid sigma
    # each site: d=1 -> (a,b)=(1,0); d=2 -> (0,0),(1,1); d=3 -> (0,1)
    from collections import Counter
    cnt = Counter(map(tuple, D.tolist()))
    for d, c in cnt.items():
        opts = []
        for ds in d:
            opts.append([(1, 0)] if ds == 1 else ([(0, 1)] if ds == 3 else [(0, 0), (1, 1)]))
        for choice in itertools.product(*opts):
            a = sum(ab[0] << k for k, ab in enumerate(choice))
            b = sum(ab[1] << k for k, ab in enumerate(choice))
            T[a, b] += c
    return T


def sweep_T(typ, P, Q):
    out = subprocess.run([HERE + '/ice', 'dense', typ, str(P), str(Q)], capture_output=True, text=True, check=True).stdout.split('\n')
    ns = int(out[0])
    return np.array([[int(t) for t in out[1 + a].split()] for a in range(ns)], dtype=np.int64)


def count3d(P, Q, N, xb, yb):
    n = P * Q
    E2 = []
    lay = layer_edges(P, Q, xb, yb)
    for z in range(N):
        for (u, v) in lay:
            E2.append((u + n * z, -1 if v < 0 else v + n * z))
        for s in range(n):
            E2.append((s + n * z, s + n * ((z + 1) % N)))
    inp = f"{n * N} {len(E2)}\n" + "\n".join(f"{u} {v}" for u, v in E2) + "\n"
    return int(subprocess.run([HERE + '/brute3d'], input=inp, capture_output=True, text=True, check=True).stdout)


def trpow(T, N):
    M = np.array(T, dtype=object)
    R = M
    for _ in range(N - 1): R = R.dot(M)
    return int(np.trace(R))


cases = [  # (sweep type, P, Q, xb, yb, Ns for 3D count)
    ('a', 2, 2, 'free', 'free', [2, 3]),
    ('a', 2, 3, 'free', 'free', [2, 3]),
    ('a', 3, 2, 'free', 'free', [2]),
    ('a', 1, 2, 'free', 'free', [2, 3]),
    ('a', 1, 3, 'free', 'free', [2, 3]),
    ('a', 3, 3, 'free', 'free', [2]),
    ('B', 2, 2, 'free', 'per', [2, 3]),
    ('B', 2, 3, 'free', 'per', [2, 3]),
    ('B', 2, 4, 'free', 'per', [2]),
    ('T', 2, 2, 'per', 'per', [2, 3]),
    ('T', 2, 3, 'per', 'per', [2]),
    ('T', 3, 2, 'per', 'per', [2]),
]
allok = True
for typ, P, Q, xb, yb, Ns in cases:
    t0 = time.time()
    Tb = brute_T(P, Q, xb, yb)
    Ts = sweep_T(typ, P, Q)
    same = np.array_equal(Tb, Ts)
    sym = np.array_equal(Ts, Ts.T)
    rho = max(abs(np.linalg.eigvals(Ts.astype(float))))
    line = f"{typ}({P},{Q}) x={xb} y={yb}: states {Ts.shape[0]}, sweep==brute: {same}, symmetric: {sym}, rho={rho:.12f}"
    for N in Ns:
        tr = trpow(Ts, N)
        if tr > 2e8:
            line += f"; N={N}: tr(T^N)={tr} (too large for brute3d, skipped)"
            continue
        c = count3d(P, Q, N, xb, yb)
        line += f"; N={N}: tr(T^N)={tr} brute3d={c} {'OK' if tr == c else 'FAIL'}"
        allok &= (tr == c)
    allok &= same
    print(line + f"  [{time.time() - t0:.1f}s]", flush=True)

# relabeling A(P,Q) vs A(Q,P)
for P, Q in [(2, 3), (2, 4), (3, 4)]:
    T1 = sweep_T('a', P, Q); T2 = sweep_T('a', Q, P)
    n = P * Q
    # site (x,y) of PxQ (index x+P*y) -> site (y,x) of QxP (index y+Q*x)
    perm = []
    for a in range(2 ** n):
        a2 = 0
        for x in range(P):
            for y in range(Q):
                if a >> (x + P * y) & 1: a2 |= 1 << (y + Q * x)
        perm.append(a2)
    perm = np.array(perm)
    ok = np.array_equal(T1, T2[np.ix_(perm, perm)])
    print(f"A({P},{Q}) == relabeled A({Q},{P}): {ok}")
    allok &= ok
print("ALL OK" if allok else "SOME FAILURE")
