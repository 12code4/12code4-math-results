"""Tests for src/z3_lower.py (run: python -m pytest tests/test_z3_lower.py -q)."""
import math
import os
import sys

import numpy as np

sys.path.insert(0, os.path.join(os.path.dirname(__file__), '..', 'src'))
import z3_lower as zl  # noqa: E402


def test_green_watson():
    g = zl.SRWGreen(3, 4)
    assert abs(g((0, 0, 0)) - zl.watson_c0_d3()) < 1e-11
    # C(0) = 1 + C(e1) at criticality, harmonicity at x != 0
    assert abs(g((0, 0, 0)) - 1 - g((1, 0, 0))) < 1e-11
    x = (1, 1, 0)
    nb = [(2, 1, 0), (0, 1, 0), (1, 2, 0), (1, 0, 0), (1, 1, 1), (1, 1, -1)]
    assert abs(g(x) - sum(g(y) for y in nb) / 6) < 1e-11


def brute_loops(d, z, A, e, L=40, R=20):
    """Exact memory-2 loop generating function at 0 (truncated at length L):
    loops avoiding A, penultimate vertex != e (e=None: no constraint)."""
    dirs = zl.directions(d)
    side = 2 * R + 1
    A = set(map(tuple, A))
    mask = np.ones((side,) * d)
    for a in A:
        mask[tuple(c + R for c in a)] = 0.0
    cur = np.zeros((2 * d,) + (side,) * d)
    for i, f in enumerate(dirs):
        if f in A:
            continue
        cur[(i,) + tuple(c + R for c in f)] = z
    origin = (R,) * d
    total = 1.0

    def collect(arr):
        s = 0.0
        for i, b in enumerate(dirs):
            if e is not None and tuple(-c for c in b) == tuple(e):
                continue
            s += arr[(i,) + origin]
        return s

    total += collect(cur)
    neg = [dirs.index(tuple(-c for c in a)) for a in dirs]
    for _ in range(L - 1):
        new = np.zeros_like(cur)
        for j, b in enumerate(dirs):
            acc = np.zeros((side,) * d)
            for i in range(2 * d):
                if neg[i] == j:
                    continue
                acc += cur[i]
            ax = next(t for t in range(d) if b[t] != 0)
            new[j] = np.roll(acc, b[ax], axis=ax) * z * mask
        cur = new
        total += collect(cur)
    return total


def test_nrw_taboo_against_bruteforce():
    d, z = 3, 0.1
    zp = z / (1 + (2 * d - 1) * z * z)
    g = zl.SRWGreen(d, 12, zp=zp)
    nrw = zl.NRW(g)
    assert abs(nrw.z - z) < 1e-14
    cases = [([], (1, 0, 0)), ([(1, 0, 0)], (0, 1, 0)), ([(1, 0, 0)], (-1, 0, 0)),
             ([(1, 0, 0), (1, 1, 0), (0, 1, 0)], (-1, 0, 0)),
             ([(0, 1, 0), (1, 1, 0), (1, 0, 0), (1, -1, 0)], (0, 0, 1))]
    for A, e in cases:
        tot, ct = nrw.loop_weights(A)
        assert abs(tot - brute_loops(d, z, A, None)) < 1e-11
        assert abs(ct[e] - brute_loops(d, z, A, e)) < 1e-11


def test_hss_table2_d3():
    """Worst-case rows of HSS Table 2, d = 3, k = 0..4 (6 digits, truncated)."""
    g = zl.SRWGreen(3, 12)
    lines = []
    res = zl.hss_table(3, g, kmax=4, out=lines.append)
    expect = {('0', 0): 3.956775, ('0', 1): 4.475817, ('0', 2): 4.492416, ('0', 3): 4.499126,
              ('0', 4): 4.502565, ('2', 0): 4.121641, ('2', 1): 4.441266, ('2', 2): 4.457137,
              ('2', 3): 4.463834, ('2', 4): 4.467350, ('2e', 0): 4.245957, ('2e', 1): 4.539419,
              ('2e', 2): 4.552467, ('2e', 3): 4.557994, ('2e', 4): 4.560903}
    for key, val in expect.items():
        assert val <= res[key] < val + 2e-6, (key, res[key])
    # optimised rows: our exact optimum of HSS (2.63)-(2.65) is >= their printed value
    printed = {2: 4.562269, 3: 4.568677, 4: 4.572140}
    for k, val in printed.items():
        assert val <= res[('2eopt', k)] < val + 2e-4
        assert abs(res[('2eopt', k)] - res[('2eholder', k)]) < 1e-6


def test_window_automaton_counts():
    """Window automaton growth rates: k=2 -> 5 (NRW), k=3 -> memory-4 root of
    x^3 - 4x^2 - 4x - 1 (HSS (2.8), d=3)."""
    states, trans, _ = zl.build_automaton(3, 3, 'window')
    n = len(states)
    M = np.zeros((n, n))
    for i, j, m, _ in trans:
        M[i, j] += m
    rho = max(abs(np.linalg.eigvals(M)))
    r = max(np.roots([1, -4, -4, -1]).real)
    assert abs(rho - r) < 1e-9


if __name__ == '__main__':
    import time
    for name, fn in list(globals().items()):
        if name.startswith('test_') and callable(fn):
            t = time.time()
            fn()
            print(f'{name}: ok ({time.time() - t:.1f}s)')
