"""Experiment (float, small K): lumped dominating chain.
Exact bits b_1..b_{k-1}; bits b_k..b_{K-1} kept only up to a projection pi(s) >= s (bitwise),
then h_full = h o pi.  Representatives: tail with at most z zeros (keep the first z zeros, fill the rest with 1).
Valid domination: replacing the window by a superset only helps the edge (attractiveness)."""
import numpy as np, sys
from edge_chain import T_float, or_masks

def proj_map(K, k, z):
    n = 1 << (K - 1); s = np.arange(n, dtype=np.int64)
    low = s & ((1 << (k - 1)) - 1)
    tail = s >> (k - 1); L = K - k
    out = np.empty(n, dtype=np.int64)
    for t in range(1 << L):
        zeros = [i for i in range(L) if not (t >> i) & 1][:z]
        tt = (1 << L) - 1
        for i in zeros: tt &= ~(1 << i)
        out[tail == t] = low[tail == t] | (tt << (k - 1))
    return out

def gain(K, k, z, p, iters=3000, tol=1e-12):
    n = 1 << (K - 1); W = or_masks(K)
    pi = proj_map(K, k, z); reps = np.unique(pi)
    h = np.zeros(n)
    for it in range(iters):
        Th = T_float(h[pi], K, p, W)
        d = Th - h
        g0, g1 = d[reps].min(), d[reps].max()
        h = Th - Th[reps[0]]
        if g1 - g0 < tol: break
    return 0.5 * (g0 + g1), len(reps)

def thresh(K, k, z, lo=0.66, hi=0.72):
    glo, _ = gain(K, k, z, lo); ghi, nr = gain(K, k, z, hi)
    for _ in range(30):
        m = 0.5 * (lo + hi); gm, nr = gain(K, k, z, m)
        if gm < 0: lo = m
        else: hi = m
    return 0.5 * (lo + hi), nr

if __name__ == "__main__":
    for (K, k, z) in [(8,8,0),(10,10,0),(12,12,0),(12,8,1),(12,8,2),(14,10,1),(14,10,2),(14,14,0),(14,8,1),(14,8,2)]:
        pt, nr = thresh(K, k, z)
        print(f"K={K} k={k} z={z} reps={nr} p*={pt:.6f}", flush=True)
