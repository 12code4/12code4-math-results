"""Check tv.sweep against a brute-force T (enumerate all layer orientations) on small layers."""
import sys, random
import numpy as np
sys.path.insert(0, '.')
from lib import quotient_graph
from itertools import product
from collections import Counter

def T_brute(Lam):
    n, E, _ = quotient_graph(Lam)
    m = len(E); D = 2 * len(Lam); H = D // 2
    bits = np.arange(1 << m, dtype=np.int64)
    ind = np.zeros((n, 1 << m), dtype=np.int8)
    for k, (u, v) in enumerate(E):
        x = ((bits >> k) & 1).astype(np.int8)
        ind[v] += x; ind[u] += 1 - x
    delta = ind.astype(np.int16) - H
    ok = np.all(np.abs(delta) <= 1, axis=0)
    T = {}
    for dvec, c in Counter(map(tuple, delta[:, ok].T.tolist())).items():
        ch = [[(0, 1)] if ds == 1 else ([(1, 0)] if ds == -1 else [(0, 0), (1, 1)]) for ds in dvec]
        for combo in product(*ch):
            ai = sum(p[0] << (n - 1 - s) for s, p in enumerate(combo))
            bi = sum(p[1] << (n - 1 - s) for s, p in enumerate(combo))
            T[(ai, bi)] = T.get((ai, bi), 0) + c
    return n, E, D, H, T

from tv import full_w
rng = random.Random(3)
P = (1 << 61) - 1
for Lam in ([[5, 0], [2, 1]], [[7, 0], [3, 1]], [[7, 0, 0], [2, 1, 0], [3, 0, 1]], [[8, 0, 0], [2, 1, 0], [3, 0, 1]]):
    n, E, D, H, T = T_brute(Lam)
    vals = [rng.randrange(1, 1 << 62) for _ in range(1 << n)]
    exact = [0] * (1 << n)
    for (a, b), c in T.items():
        exact[b] += c * vals[a]
    v = np.array(vals, dtype=np.uint64)
    orders = [list(range(len(E))), rng.sample(range(len(E)), len(E))]
    for oi, order in enumerate(orders):
        for Bs in ((), (0,), (1, n - 1)):
            w64 = full_w(v, n, E, order, D, H, None, Bs)
            wp = full_w(v % np.uint64(P), n, E, order, D, H, P, Bs)
            ok64 = all(int(w64[b]) == exact[b] % (1 << 64) for b in range(1 << n))
            okp = all(int(wp[b]) == exact[b] % P for b in range(1 << n))
            print(Lam, "n=%d order%d B=%s mod2^64 %s modP %s" % (n, oi, Bs, ok64, okp))
            assert ok64 and okp
print("all sweep checks pass")
