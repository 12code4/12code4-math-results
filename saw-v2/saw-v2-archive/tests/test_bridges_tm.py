"""Fast tests for src/bridges_tm.py (whole file < 10 s)."""
import math
import os
import sys
from fractions import Fraction

import numpy as np

sys.path.insert(0, os.path.join(os.path.dirname(__file__), '..', 'src'))

import bridges_tm as bt  # noqa: E402


def bridges(nmax, lmax):
    """All bridges (Jensen's convention) with n <= nmax steps, span <= lmax, as vertex lists."""
    out = []
    walk = [(0, 0), (1, 0)]
    seen = set(walk)

    def rec():
        x = walk[-1][0]
        if x == max(p[0] for p in walk):
            out.append(list(walk))
        if len(walk) - 1 == nmax:
            return
        for dx, dy in ((1, 0), (-1, 0), (0, 1), (0, -1)):
            q = (walk[-1][0] + dx, walk[-1][1] + dy)
            if 1 <= q[0] <= lmax and q not in seen:
                walk.append(q); seen.add(q)
                rec()
                walk.pop(); seen.discard(q)

    rec()
    return out


def crossings(w, k):
    """# edges of w between columns k and k+1."""
    return sum(1 for a, b in zip(w, w[1:]) if {a[0], b[0]} == {k, k + 1})


def is_bridge(w):
    xs = [p[0] for p in w]
    return len(set(w)) == len(w) and all(xs[0] < x <= xs[-1] for x in xs[1:])


def is_irreducible(w):
    l = w[-1][0] - w[0][0]
    return is_bridge(w) and all(crossings(w, k) >= 2 for k in range(1, l))


def test_tm_series_matches_brute_force():
    b, a = bt.brute_bridges(14, 4)
    for l in range(2, 5):
        ser = bt.StripTM(l).series(14)
        assert ser[1:] == [b.get((n, l), 0) for n in range(1, 15)]


def test_state_invariant_lemma3():
    for L in range(2, 7):
        tm = bt.CellTM(L)
        for lst in tm.lists:
            assert all(bt.valid_state(t) for t in lst)


def test_rigorous_bounds_small_L():
    tms = [None, None]
    want = {2: '2.517367275', 3: '2.558357607', 4: '2.579607528', 5: '2.592451078'}
    x = 0.42
    for L in range(2, 6):
        tms.append(bt.CellTM(L))
        x = bt.kesten_root(tms, x)
        xc = x * (1 + 1e-12)
        s, Blo, Bhi, Alo, Ahi, _ = bt.certify(tms, xc)
        assert s >= 1
        assert all(Blo[l] <= Bhi[l] and Bhi[l] - Blo[l] < Fraction(1, 10 ** 12) * Bhi[l]
                   for l in range(1, L + 1))
        assert f"{float(bt.floor_dec(1 / Fraction(xc))):.9f}" == want[L]
    # L = 1 is 1 + sqrt(2)
    assert abs(1 / (math.sqrt(2) - 1) - (1 + math.sqrt(2))) < 1e-12


def test_row_and_cell_matrices_agree():
    x = 0.385
    for L in (3, 5):
        v1 = bt.StripTM(L).evaluate(x, rigorous=False, rtol=1e-14)[0]
        v2 = bt.CellTM(L).evaluate(x, rigorous=False, rtol=1e-14)[0]
        assert abs(v1 - v2) < 1e-12 * v1


def test_truncated_series_converge_to_point_value():
    L = 4
    tms = [None, None] + [bt.StripTM(l) for l in range(2, L + 1)]
    out, _ = bt.ntrunc(L, [40, 160], tms)
    xr = bt.kesten_root(tms, 0.40)
    assert out[40] < out[160] <= 1 / xr + 1e-9
    assert abs(out[160] - 1 / xr) < 1e-9


def test_marked_recursion_against_brute_force():
    # spans <= 3, lengths <= 17 at x = 0.15: length truncation < 1e-4 relative, float
    # cancellation ~1e-8; a wrong recursion term would be an O(1) relative error
    x, y = 0.15, 0.5
    ws = [w for w in bridges(17, 3) if is_irreducible(w)]
    tms = [None, None] + [bt.CellTM(l) for l in range(2, 4)]
    _, Am = bt.marked_irreducible(tms, x, y, 3)
    for l in range(2, 4):
        for k in range(1, l):
            brute = sum(x ** (len(w) - 1) * y ** crossings(w, k)
                        for w in ws if w[-1][0] == l)
            assert abs(brute - Am[l][k]) < 2e-3 * Am[l][k]


def insert_column(w, k):
    """Ins_k: shift columns > k right by one; each edge crossing k|k+1 gets a midpoint."""
    out = []
    for a, b in zip(w, w[1:]):
        if not out:
            out.append(a if a[0] <= k else (a[0] + 1, a[1]))
        b2 = b if b[0] <= k else (b[0] + 1, b[1])
        if {a[0], b[0]} == {k, k + 1}:
            out.append((k + 1, a[1]))
        out.append(b2)
    return out


def test_column_insertion_lemma():
    ws = [w for w in bridges(13, 3) if is_irreducible(w) and w[-1][0] >= 2]
    for k in (1, 2):
        imgs = set()
        for w in ws:
            l = w[-1][0]
            if k >= l:
                continue
            v = insert_column(w, k)
            assert is_irreducible(v) and v[-1][0] == l + 1
            assert len(v) - len(w) == crossings(w, k)
            imgs.add(tuple(v))
        assert len(imgs) == sum(1 for w in ws if k < w[-1][0])   # injective
