"""Erdős #708, g(9)-g(11) relay (2026-12-13).  Prepare input for gx_tv_claude.c.
For every M with M in GS(M; r) and |GS(M; r)| >= n (M < r(r+1)(r+2), Lemma GS), print
   M k d_1 .. d_k            (GS(M; r) sorted, d_k = M)
   P np p_1 .. p_np          (primes <= r)
   then for each prime: H Emax H_p(0) .. H_p(Emax)  (H_p as in Theorem TV, H_p(0) = 0)
GS from induct_lp_gs_claude.gs_list; H_p from induct_tv_residual_claude.Hp.
usage: python3 gx_prep_claude.py n r > file"""
import sys, os
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..'))
from induct_lp_gs_claude import gs_list, primes_upto, factor
from induct_tv_residual_claude import Hp
n, r = int(sys.argv[1]), int(sys.argv[2])
ps = primes_upto(r)
for M in range(2, r * (r + 1) * (r + 2)):
    G = gs_list(M, r)
    if M not in G or len(G) < n: continue
    print("M", M, len(G), *G)
    emax = {p: sum(sorted((factor(d, ps).get(p, 0) for d in G), reverse=True)[:n]) for p in ps}
    print("P", len(ps), *ps)
    for p in ps:
        E = emax[p]
        print("H", E, 0, *[Hp(p, e, M) for e in range(1, E + 1)])
