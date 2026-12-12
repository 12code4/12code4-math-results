"""Fast tests for the technique-scout prototypes (whole file < 15 s; run directly or with pytest)."""
import math
import os
import sys

import numpy as np

sys.path.insert(0, os.path.join(os.path.dirname(__file__), '..', 'src'))

import bridges_height as bh  # noqa: E402
import bridges_prune as bp  # noqa: E402
import bridges_tm as bt  # noqa: E402
import pt_automaton as pa  # noqa: E402
import pt_bisim as pb  # noqa: E402


def test_column_tm_matches_dfs():
    """Height-restricted irreducible bridges: column TM series == DFS (H <= 6, n <= 15, l <= 5)."""
    N, lmax = 15, 5
    for H in range(1, 7):
        ring = bh.poly_ring(N)
        SH = bh.ColumnTM(H, **ring).by_span(lmax)
        SH1 = bh.ColumnTM(H - 1, **ring).by_span(lmax) if H > 1 else [ring['zero']()] * lmax
        br = bh.brute_irreducible_extent(N, lmax, H)
        for l in range(1, lmax + 1):
            assert [int(v) for v in SH[l - 1] - SH1[l - 1]] == [br.get((n, l), 0) for n in range(N + 1)]


def test_sparse_equals_dict_tm():
    x = 0.38
    for H in range(2, 7):
        a = bh.SparseColumnTM(H).by_span(x, 10)
        b = bh.ColumnTM(H, **bh.float_ring(x)).by_span(10)
        assert all(abs(p - q) <= 1e-13 * max(q, 1e-300) for p, q in zip(a, b))


def test_height_limit_converges_to_A_l():
    """D_3^{(H)} -> A_3 as H grows (x = 1/2.6)."""
    x = 1 / 2.6
    tms = [None, None, bt.CellTM(2), bt.CellTM(3)]
    _, _, A = bt.kesten_sum_float(tms, x)
    prev = None
    fr = []
    for H in range(2, 15):
        S = bh.SparseColumnTM(H).by_span(x, 3)
        if prev is not None:
            fr.append((S[2] - prev[2]) / A[3])
        prev = S
    assert all(b >= a - 1e-12 for a, b in zip(fr, fr[1:])) and 0.9 < fr[-1] <= 1 + 1e-12


def test_pruning_is_a_lower_bound():
    L, x = 7, 1 / 2.607035935
    tm = bt.CellTM(L)
    B, _, _ = tm.evaluate(x, rigorous=False, rtol=1e-14)
    for K in (50, 200, 500):
        for mode in ('f',):
            P, _ = bp.pruned_value(tm.stages(), x, tm.nstates, K, mode)
            assert P <= B * (1 + 1e-12)


def test_bisimulation_preserves_rho():
    states, src, dst, _ = pa.build('sq', 10)
    n = len(states)
    nb, part = pb.coarsest_lumping(n, src, dst)
    assert nb == 249 and n == 364
    rep = {}
    for s in range(n):
        rep.setdefault(part[s], s)
    ls = [(part[s], part[t]) for s, t in zip(src.tolist(), dst.tolist()) if rep[part[s]] == s]
    e1, _, _ = pa.certify(src, dst, n, iters=3000)
    e2, _, _ = pa.certify(np.array([a for a, _ in ls]), np.array([b for _, b in ls]), nb, iters=3000)
    assert abs(e1 - e2) < 1e-10


if __name__ == '__main__':
    for name, f in list(globals().items()):
        if name.startswith('test_'):
            f()
            print(name, 'ok')
