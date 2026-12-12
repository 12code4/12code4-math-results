"""Truncated power series of the LEAD's recursion (src/window/dag.py build()), to compare with a direct count.
T_p = 1 for pairs with empty child set; T_p = V[p,0,ctx0]; V[me] = sum x*T[q]*V[nx]; total = x*sum_C T[(root,C)].
Usage (from src/window): python3 ../referee_window/series_lead.py d N"""
import sys, time
import numpy as np
sys.path.insert(0, '.')
from dag import build

def series(B, N):
    plist, dplist, terms, pr = B['plist'], B['dplist'], B['terms'], B['pair_root']
    NP, ND = len(plist), len(dplist)
    t = np.array(terms, dtype=np.int64)
    layers = []
    for j in sorted(set(t[:, 0].tolist()), reverse=True):
        tj = t[t[:, 0] == j]
        layers.append((tj[:, 1], tj[:, 2], np.where(tj[:, 3] < 0, ND, tj[:, 3])))
    prr = np.array([pr[p] for p in range(NP)], dtype=np.int64)
    empty = prr < 0
    T = np.zeros((NP, N+1), dtype=object); T[:] = 0
    T[empty, 0] = 1
    for it in range(N+1):
        V = np.zeros((ND+1, N+1), dtype=object); V[:] = 0
        V[ND, 0] = 1
        for me, q, nx in layers:
            # contribution x * T[q] * V[nx], truncated at degree N
            contrib = np.zeros((len(me), N+1), dtype=object); contrib[:] = 0
            for a in range(N):
                for b in range(N-a):
                    contrib[:, a+b+1] += T[q, a] * V[nx, b]
            for i in range(len(me)):
                V[me[i]] += contrib[i]
        Tn = np.zeros((NP, N+1), dtype=object); Tn[:] = 0
        Tn[empty, 0] = 1
        ne = ~empty
        Tn[ne] = V[prr[ne]]
        T = Tn
    root = B['root']
    tot = np.zeros(N+1, dtype=object); tot[:] = 0
    for p, (st, C) in enumerate(plist):
        if st == root:
            tot += T[p]
    # total = x * sum_C T[(root,C)]
    return [int(tot[n-1]) for n in range(1, N+1)]

if __name__ == '__main__':
    d, N = int(sys.argv[1]), int(sys.argv[2])
    t0 = time.time()
    B = build(d)
    print(f"lead recursion series d={d}:", series(B, N), f"{time.time()-t0:.1f}s", flush=True)
