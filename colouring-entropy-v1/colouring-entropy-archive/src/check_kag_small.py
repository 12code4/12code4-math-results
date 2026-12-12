"""Exact checks for the kagome q-colouring transfer matrices (small sizes).

Kagome graph used throughout (columns x, lines j mod 2p):
  line vertices L(x,j); line edges L(x,j)-L(x+1,j);
  middle vertex Mid(x,j) for j = x (mod 2), adjacent to L(x,j), L(x+1,j), L(x,j+1), L(x+1,j+1).
Row transfer (column x -> x+1), middle vertices summed out:
  T_s(a,b) = prod_j [a_j != b_j] * prod_{j = s mod 2} (q - |{a_j,b_j,a_{j+1},b_{j+1}}|).
Checks:
 (1) torus (2p lines, 2m columns): brute-force count == tr((T_0 T_1)^m)
 (2) cylinder (2p lines periodic, columns 0..K-1 free, middles only between columns):
     brute force == 1^T T_0 T_1 T_0 ... (K-1 factors) 1 == tr((A A^T)^p)  (column operator).
"""
import itertools, sys
import numpy as np

def count(nv, edges, q):
    adj = [[] for _ in range(nv)]
    for a, b in edges:
        if a > b: a, b = b, a
        adj[b].append(a)
    col = [0]*nv
    def rec(i):
        if i == nv: return 1
        s = 0
        for c in range(q):
            if all(col[k] != c for k in adj[i]):
                col[i] = c; s += rec(i+1)
        return s
    return rec(0)

def kag_graph(P, ncols, torus):
    # P lines (even), ncols columns; torus: columns periodic
    idx = {}
    def v(key):
        if key not in idx: idx[key] = len(idx)
        return idx[key]
    edges = []
    xs = range(ncols)
    for x in xs:
        for j in range(P):
            v(('L', x, j))
    lastx = ncols if torus else ncols-1
    for x in range(lastx):
        x1 = (x+1) % ncols
        for j in range(P):
            edges.append((v(('L', x, j)), v(('L', x1, j))))
        for j in range(P):
            if (j - x) % 2 == 0:
                m = v(('M', x, j)); j1 = (j+1) % P
                for y in (('L', x, j), ('L', x1, j), ('L', x, j1), ('L', x1, j1)):
                    edges.append((m, v(y)))
    return len(idx), edges

def Tmat(P, q, s):
    states = list(itertools.product(range(q), repeat=P))
    n = len(states)
    T = np.zeros((n, n), dtype=object)
    for i, a in enumerate(states):
        for k, b in enumerate(states):
            if any(a[j] == b[j] for j in range(P)): continue
            w = 1
            for j in range(P):
                if (j - s) % 2 == 0:
                    j1 = (j+1) % P
                    w *= q - len({a[j], b[j], a[j1], b[j1]})
                    if w == 0: break
            T[i, k] = w
    return T

def Amat(K, q):
    # line 0, columns 0..K-1; gap below: Mid(x,-1) for x odd; gap above: Mid(x,0) for x even (x<=K-2)
    below = [x for x in range(K-1) if x % 2 == 1]
    above = [x for x in range(K-1) if x % 2 == 0]
    U = list(itertools.product(range(q), repeat=len(below)))
    V = list(itertools.product(range(q), repeat=len(above)))
    lines = [c for c in itertools.product(range(q), repeat=K) if all(c[i] != c[i+1] for i in range(K-1))]
    A = np.zeros((len(U), len(V)), dtype=object)
    for iu, u in enumerate(U):
        for iv, vv in enumerate(V):
            s = 0
            for c in lines:
                ok = all(u[t] != c[x] and u[t] != c[x+1] for t, x in enumerate(below)) and \
                     all(vv[t] != c[x] and vv[t] != c[x+1] for t, x in enumerate(above))
                s += ok
            A[iu, iv] = s
    return A

def mpow(M, k):
    R = np.identity(M.shape[0], dtype=object)
    for _ in range(k): R = R.dot(M)
    return R

ok = True
for q in (3, 4):
    for P, m in [(2, 1), (2, 2), (4, 1)] if q == 3 else [(2, 1), (2, 2)]:
        nv, E = kag_graph(P, 2*m, True)
        bf = count(nv, E, q)
        T0, T1 = Tmat(P, q, 0), Tmat(P, q, 1)
        tr = np.trace(mpow(T0.dot(T1), m))
        print('torus q=%d P=%d cols=%d brute=%d trace=%d' % (q, P, 2*m, bf, tr)); ok &= (bf == tr)
    for P, K in [(2, 2), (2, 3), (2, 4), (4, 3)] if q == 3 else [(2, 3), (2, 4)]:
        nv, E = kag_graph(P, K, False)
        bf = count(nv, E, q)
        T = [Tmat(P, q, 0), Tmat(P, q, 1)]
        vec = np.ones(q**P, dtype=object)
        for x in range(K-1): vec = T[x % 2].dot(vec)
        rowz = sum(vec)
        A = Amat(K, q)
        Y = A.dot(A.T)
        colz = np.trace(mpow(Y, P//2))
        print('cyl q=%d P=%d K=%d brute=%d row=%d col=%d' % (q, P, K, bf, rowz, colz))
        ok &= (bf == rowz == colz)
print('ALL OK' if ok else 'MISMATCH')
