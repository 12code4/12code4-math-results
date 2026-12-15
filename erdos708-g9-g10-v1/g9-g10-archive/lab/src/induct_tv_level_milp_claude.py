r"""Erdős #708, induction lane (2026-12-03): second exact max-TV scan, independent of the Sonnet MILP.

For each M with M in GS(M; 2n-2) and |GS| >= n, computes max T(A) = sum_p H_p(e_p) over n-sets
A inside GS(M; 2n-2) with max A = M (T and H_p as in induct_tv_residual_claude.py, i.e. Theorem TV).

Formulation ("level" MILP, different from the threshold MILP in induct_tv11_indep_sonnet.py):
  x_d in {0,1} for d in GS \ {M}, sum x_d = n - 1;
  for each prime p: z_{p,e} in {0,1} for e in [v_p(M), e_max(p)], sum_e z_{p,e} = 1,
                    sum_e e z_{p,e} = v_p(M) + sum_d v_p(d) x_d;
  maximise sum_p sum_e H_p(e) z_{p,e}.
GS enumeration and H_p come from this lane's own code (induct_lp_gs_claude.gs_list, Hp).
Every optimum is re-evaluated directly from the chosen set (assert).  Solver: HiGHS via scipy.

Usage: python3 induct_tv_level_milp_claude.py N OUTFILE [Mlo Mhi [r]]
"""
import sys, time
import numpy as np
from scipy.optimize import milp, LinearConstraint, Bounds
from scipy.sparse import lil_matrix
sys.path.insert(0, __file__.rsplit('/', 1)[0])
from induct_lp_gs_claude import gs_list, primes_upto, factor
from induct_tv_residual_claude import Hp


def solve(n, M, G, ps):
    others = [d for d in G if d != M]
    fM = factor(M, ps); fs = [factor(d, ps) for d in others]
    prs = sorted({p for f in fs + [fM] for p in f})
    m = len(others)
    blocks = []                       # (p, base, levels)
    for p in prs:
        base = fM.get(p, 0)
        top = sorted((f.get(p, 0) for f in fs), reverse=True)[:n - 1]
        blocks.append((p, base, list(range(base, base + sum(top) + 1))))
    nz = sum(len(l) for _, _, l in blocks); nv = m + nz
    A = lil_matrix((1 + 2 * len(blocks), nv)); lo = []; hi = []; c = np.zeros(nv)
    A[0, :m] = 1; lo.append(n - 1); hi.append(n - 1)
    col = m; row = 1
    for p, base, levels in blocks:
        for j, e in enumerate(levels):
            A[row, col + j] = 1                      # one level
            A[row + 1, col + j] = e                  # level = demand
            c[col + j] = -(Hp(p, e, M) if e else 0)
        for k, f in enumerate(fs):
            if f.get(p): A[row + 1, k] = -f[p]
        lo += [1, base]; hi += [1, base]
        col += len(levels); row += 2
    res = milp(c, constraints=LinearConstraint(A.tocsr(), lo, hi), integrality=np.ones(nv),
               bounds=Bounds(0, 1), options={"mip_rel_gap": 0})
    assert res.status == 0, (M, res.message)
    chosen = [others[k] for k in range(m) if res.x[k] > 0.5] + [M]
    assert len(chosen) == n
    e = {}
    for d in chosen:
        for p, k in factor(d, ps).items(): e[p] = e.get(p, 0) + k
    T = sum(Hp(p, k, M) for p, k in e.items())
    assert abs(T + res.fun) < 1e-6, (M, T, res.fun)
    return T, sorted(chosen)


def main():
    n = int(sys.argv[1]); out = sys.argv[2]
    r = int(sys.argv[5]) if len(sys.argv) > 5 else 2 * n - 2   # 2026-12-13: optional r
    lo = int(sys.argv[3]) if len(sys.argv) > 3 else 2
    hi = int(sys.argv[4]) if len(sys.argv) > 4 else (r * (r + 1) * (r + 2) if len(sys.argv) > 5 else r * r * (r + 2))
    ps = primes_upto(r); t0 = time.time(); lines = []; feas = []; worst = 0
    with open(out, "w") as fh:
        for M in range(lo, hi + 1):
            G = gs_list(M, r)
            if M not in G or len(G) < n: continue
            feas.append(M)
            T, w = solve(n, M, G, ps); worst = max(worst, T)
            fh.write(f"M={M} |GS|={len(G)} maxTV={T} witness {w}\n"); fh.flush()
        fh.write(f"Feasible M count={len(feas)} in [{lo}, {hi}]\nFeasible M list: {feas}\n")
        fh.write(f"overall max TV={worst} <= {2 * n}: {worst <= 2 * n}\nruntime {time.time() - t0:.1f}s\n")


if __name__ == "__main__":
    main()
