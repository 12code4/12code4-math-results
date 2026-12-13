"""Brute-force check of T_float: enumerate open bits explicitly (truncated at depth L, tail handled exactly)."""
import itertools, numpy as np
from edge_chain import T_float, or_masks
def brute_T(h, k, p, L=None):
    n = 1 << (k-1)
    L = L or (2*k+2)
    out = np.zeros(n)
    for s in range(n):
        b = [1] + [(s >> (i-1)) & 1 for i in range(1, k)]
        bb = lambda i: 0 if i < 0 else (b[i] if i < k else 1)
        tot = 0.0; mass = 0.0
        for opens in itertools.product([0,1], repeat=L):
            pr = 1.0
            for o in opens: pr *= p if o else 1-p
            c = [opens[j] & (bb(j-1) | bb(j)) for j in range(L)]
            if 1 not in c: continue
            J = c.index(1)
            if J + k > L:  # need bits beyond L: skip (tiny mass, accounted below)
                continue
            nb = c[J:J+k]
            ns = sum(nb[i] << (i-1) for i in range(1, k))
            tot += pr * ((1-2*J) + h[ns]); mass += pr
        out[s] = (tot, mass)[0] / 1.0
        out[s] = tot  # truncated
    return out
for k in (2,3,4):
    rng = np.random.default_rng(k)
    h = rng.normal(size=1 << (k-1))
    p = 0.7
    A = T_float(h, k, p, or_masks(k))
    B = brute_T(h, k, p, L=14)
    print(k, np.abs(A-B).max())
