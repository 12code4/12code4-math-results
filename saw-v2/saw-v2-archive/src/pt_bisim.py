"""Technique-scout prototype (2026-10-15): exact counting bisimulation (partition
refinement, Paige-Tarjan / Kanellakis-Smolka style, as in formal verification) applied to
the Poenitz-Tittmann automaton AFTER symmetry lumping.

Statement [proved, standard]: let M be the 0/1(-multiplicity) transition matrix and let a
partition B of the states satisfy: for all states s, s' in the same block and every
block C, sum_{t in C} M[s,t] = sum_{t in C} M[s',t]  (ordinary lumpability).  With P the
block-indicator matrix, M P = P Mhat.  If M is irreducible (on the reachable class) with
Perron vector v > 0, then Mhat^T-Perron: rho(Mhat) = rho(M) (Mhat's eigenvalues are a
subset of M's and Mhat has a positive eigenvector Mhat (P^+ ...) - simplest: any
positive x with Mhat x <= lam x lifts to P x > 0 with M P x = P Mhat x <= lam P x, so
the Collatz-Wielandt certificate of Mhat IS a certificate for M).  So the upper-bound
pipeline may run on Mhat; the a_n counts are also preserved (e0^T M^n 1 = e0^T P Mhat^n 1).

Question tested here: how much smaller is the coarsest such partition than the
symmetry-lumped automaton (pt_automaton.py)?  If >> 1, larger k fits in memory.

Usage: python pt_bisim.py sq 6 12      (lattice, kmin, kmax)
       python pt_bisim.py cub 4 9
"""
import sys
import time
from collections import Counter

import numpy as np

import pt_automaton as pa


def coarsest_lumping(n, src, dst):
    succ = [[] for _ in range(n)]
    for s, t in zip(src.tolist(), dst.tolist()):
        succ[s].append(t)
    block = [0] * n
    nblocks = 1
    while True:
        sig = {}
        new = [0] * n
        for s in range(n):
            key = (block[s], tuple(sorted(Counter(block[t] for t in succ[s]).items())))
            b = sig.get(key)
            if b is None:
                b = sig[key] = len(sig)
            new[s] = b
        if len(sig) == nblocks:
            return nblocks, new
        block, nblocks = new, len(sig)


def main():
    lat, kmin, kmax = sys.argv[1], int(sys.argv[2]), int(sys.argv[3])
    for k in range(kmin, kmax + 1):
        t0 = time.time()
        if lat == 'cub':
            states, src, dst = pa.build_zd(3, k)
        else:
            states, src, dst, _ = pa.build(lat, k)
        n = len(states)
        nb, part = coarsest_lumping(n, src, dst)
        # sanity: spectral radius of the lumped matrix equals the original (float)
        est, _, _ = pa.certify(src, dst, n, iters=3000)
        P = np.array(part)
        # lumped matrix: rows = one representative per block
        rep = {}
        for s in range(n):
            rep.setdefault(part[s], s)
        lsrc, ldst = [], []
        for s, t in zip(src.tolist(), dst.tolist()):
            if rep[part[s]] == s:
                lsrc.append(part[s]); ldst.append(part[t])
        est2, _, _ = pa.certify(np.array(lsrc), np.array(ldst), nb, iters=3000)
        print(f"{lat} k={k:2d} states={n:8d} bisim-blocks={nb:8d} ratio={n/nb:6.3f} "
              f"rho={est:.10f} rho_lumped={est2:.10f} ({time.time()-t0:.1f}s)", flush=True)


if __name__ == '__main__':
    main()
