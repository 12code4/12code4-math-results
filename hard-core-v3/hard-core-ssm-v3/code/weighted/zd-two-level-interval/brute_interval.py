#!/usr/bin/env python3
"""Consistency test of w2check_zd against the ORIGINAL two-level objective (float, independent of the
u/V reformulation and of the duality used by the checker).

At a fixed lam' the original objective (proof of Theorem W2, notes/sup-potential-z3.md §5) is, for a
presence pattern P of child copies of s and grandchild values s_ij in [0, G(lam')] (one per transition copy
of the child state, zero-weight ones included):
    Obj = sqrt(G(lam' prod_{i in P}(1 - t_i))) * sum_{i in P} t_i sum_j sqrt(s_ij) z_ij,
    t_i = G(R_i),  R_i = lam' prod_j (1 - s_ij)          (absent copies: t = 0, no term).
Theorem W2-I claims Obj <= Phibar_s(z) for every lam' in [lam_lo, lam_hi]; w2check_zd's rigorous
pattern-exact bound Bex >= Phibar_s.  We test Obj <= Bex by (a) uniform random feasible points and
(b) local maximisation (L-BFGS-B, multistart) of Obj over s for random patterns and random lam'.

usage: brute_interval.py DUMP Z EVALFILE LAMLO LAMHI NRAND NOPT SEED OUT
  EVALFILE: lines "s z D prim B1 Bex mu" from `w2check_zd eval` run with the same lam_lo, lam_hi.
"""
import sys, math
import numpy as np
from scipy.optimize import minimize

def load_dump(fn):
    nst, ntr = (int(x) for x in np.fromfile(fn, dtype='<u8', count=2))
    rowp = np.fromfile(fn, dtype='<u8', count=nst + 1, offset=16).astype(np.int64)
    col = np.fromfile(fn, dtype='<u4', count=ntr, offset=16 + 8 * (nst + 1)).astype(np.int64)
    mul = np.fromfile(fn, dtype='u1', count=ntr, offset=16 + 8 * (nst + 1) + 4 * ntr).astype(np.int64)
    return nst, rowp, col, mul

G = lambda x: x / (1 + x)

def main():
    dump, zf, evf, llo, lhi, nrand, nopt, seed, out = sys.argv[1:10]
    llo, lhi, nrand, nopt = float(llo), float(lhi), int(nrand), int(nopt)
    rng = np.random.default_rng(int(seed))
    nst, rowp, col, mul = load_dump(dump)
    z = np.fromfile(zf, dtype='<f8')
    rows = [l.split() for l in open(evf) if l.strip()]
    fo = open(out, 'w')
    worst_r = 0.0; worst_o = 0.0; arg_o = None
    for r in rows:
        s = int(r[0]); Bex = float(r[5])
        # child copies: list of grandchild weight vectors (each transition copy separately)
        kids = []
        for e in range(rowp[s], rowp[s + 1]):
            c = col[e]; gz = []
            for e2 in range(rowp[c], rowp[c + 1]):
                gz += [z[col[e2]]] * int(mul[e2])
            for _ in range(int(mul[e])): kids.append(np.array(gz, dtype=float))
        nk = len(kids)
        if nk == 0 or sum(len(g) for g in kids) == 0:
            fo.write("%d %.17g nochildren\n" % (s, Bex)); continue   # objective identically 0
        sizes = np.array([len(g) for g in kids]); zall = np.concatenate(kids) if sizes.sum() else np.zeros(0)
        idx = np.concatenate([[0], np.cumsum(sizes)])
        def obj(sv, pres, lam):
            # sv: (..., total grandchildren) values in [0, G(lam)]; pres: (..., nk) 0/1
            lg = np.log1p(-sv)
            Vsum = np.zeros(sv.shape[:-1] + (nk,))
            Ssum = np.zeros(sv.shape[:-1] + (nk,))
            for i in range(nk):
                a, b = idx[i], idx[i + 1]
                Vsum[..., i] = lg[..., a:b].sum(-1)
                Ssum[..., i] = (np.sqrt(sv[..., a:b]) * zall[a:b]).sum(-1)
            R = lam[..., None] * np.exp(Vsum); t = G(R) * pres
            F = lam * np.prod(1 - t, axis=-1)
            return np.sqrt(G(F)) * (t * Ssum).sum(-1)
        # (a) random feasible points
        lam = rng.uniform(llo, lhi, nrand); lam[:nrand // 10] = lhi; lam[nrand // 10: nrand // 5] = llo
        pres = (rng.random((nrand, nk)) < rng.uniform(0.3, 1.0, (nrand, 1))).astype(float)
        u = rng.random((nrand, len(zall)))
        u = np.where(rng.random((nrand, 1)) < 0.5, u, u ** 0.2)          # half of the samples pushed to the top
        sv = G(lam)[:, None] * u
        vals = obj(sv, pres, lam)
        if Bex <= 0:
            print('state %d: Bex = 0 but max sampled objective %.3g' % (s, vals.max())); worst_r = max(worst_r, 1e9 * vals.max()); continue
        rr = vals.max() / Bex
        # (b) local maximisation for random patterns / lam'
        best_o = 0.0
        for k in range(nopt):
            lamk = lhi if k % 3 == 0 else (llo if k % 3 == 1 else rng.uniform(llo, lhi))
            pk = np.ones(nk) if k < 2 else (rng.random(nk) < 0.7).astype(float)
            Gl = G(lamk); lamarr = np.array(lamk)
            f = lambda w: -obj((Gl * np.clip(w, 0, 1))[None, :], pk[None, :], lamarr[None])[0]
            w0 = rng.random(len(zall)) ** 0.3
            res = minimize(f, w0, method='L-BFGS-B', bounds=[(0, 1)] * len(zall), options={'maxiter': 300})
            best_o = max(best_o, -res.fun)
        ro = best_o / Bex
        worst_r = max(worst_r, rr)
        if ro > worst_o: worst_o, arg_o = ro, s
        fo.write("%d %.17g %.12f %.12f\n" % (s, Bex, rr, ro)); fo.flush()
    print("states %d  max random-sample Obj/Bex = %.12f   max optimised Obj/Bex = %.12f (state %s)   (must be <= 1)"
          % (len(rows), worst_r, worst_o, arg_o))

if __name__ == "__main__":
    main()
