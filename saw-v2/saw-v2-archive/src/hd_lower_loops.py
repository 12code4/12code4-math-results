"""Exact memory-2 (non-backtracking) loop counts in Z^d as polynomials in d.

Used by hd_lower_uniform.py (uniform-in-d lower bound via Theorem H, window-2
automaton, p -> infinity).  A loop is a non-backtracking walk of length n from 0
to 0 that avoids a taboo set A, and whose last step is not -e (penultimate
vertex != e, e = the next backbone step).  Axes are labelled canonically: the
`a` axes fixed by the state and by e are 0..a-1; every further axis is
introduced in order, with multiplicity 2(d - u) (sign and choice of unused
axis), so the count is an exact polynomial in d, valid for every d >= a.

Polynomials are tuples of Python ints, lowest degree first.
"""
from functools import lru_cache
import itertools
import sys


def padd(p, q):
    n = max(len(p), len(q))
    return tuple((p[i] if i < len(p) else 0) + (q[i] if i < len(q) else 0) for i in range(n))


def pmul_lin(p, c0, c1):
    """p * (c0 + c1 d)."""
    out = [0] * (len(p) + 1)
    for i, c in enumerate(p):
        out[i] += c * c0
        out[i + 1] += c * c1
    return tuple(out)


def peval(p, d):
    return sum(c * d ** i for i, c in enumerate(p))


def loop_poly(n, a, A, e, nbw_start=None):
    """Number of NBW closed walks of length n from 0 avoiding A (set of tuples
    over the first `a` axes) whose last step != -e (e = (axis, sign) or None).
    Returns a polynomial in d."""
    W = a + n // 2 + 1
    Aset = set(tuple(list(x) + [0] * (W - len(x))) for x in A)
    zero = (0,) * W
    bad_last = None if e is None else (e[0], -e[1])

    @lru_cache(maxsize=None)
    def go(pos, last, u, r):
        dist = sum(abs(c) for c in pos)
        if dist > r or (dist - r) % 2:
            return ()
        if r == 0:
            if pos == zero and last != bad_last:
                return (1,)
            return ()
        tot = ()
        for ax in range(u + 1):
            if ax == W:
                break
            signs = (1, -1) if ax < u else (1,)
            for sg in signs:
                if last is not None and last == (ax, -sg):
                    continue
                q = list(pos)
                q[ax] += sg
                q = tuple(q)
                if q in Aset:
                    continue
                sub = go(q, (ax, sg), max(u, ax + 1), r - 1)
                if not sub:
                    continue
                if ax == u:
                    sub = pmul_lin(sub, -2 * u, 2)   # 2(d - u) choices
                tot = padd(tot, sub)
        return tot

    return go(zero, nbw_start, a, n)


# window-2 classes: (name, a, A, e).  Last two backbone steps x then y arrive at 0.
# S: x = y = +e0.  T: x = +e0, y = +e1.  A = {-y, -x-y}.
CLASSES = {
    'SS': (1, [(-1,), (-2,)], (0, 1)),
    'ST': (2, [(-1, 0), (-2, 0)], (1, 1)),
    'TS': (2, [(0, -1), (-1, -1)], (1, 1)),
    'TT1': (2, [(0, -1), (-1, -1)], (0, 1)),
    'TT2': (2, [(0, -1), (-1, -1)], (0, -1)),
    'TT3': (3, [(0, -1, 0), (-1, -1, 0)], (2, 1)),
}


def brute(n, d, A, e):
    """Direct enumeration at concrete d (check only)."""
    dirs = []
    for i in range(d):
        for s in (1, -1):
            v = [0] * d
            v[i] = s
            dirs.append(tuple(v))
    Aset = set(tuple(list(x) + [0] * (d - len(x))) for x in A)
    ev = None
    if e is not None:
        ev = [0] * d
        ev[e[0]] = e[1]
        ev = tuple(ev)
    cnt = 0

    def rec(pos, last, r):
        nonlocal cnt
        if sum(abs(c) for c in pos) > r:
            return
        if r == 0:
            if all(c == 0 for c in pos) and (ev is None or tuple(-c for c in last) != ev):
                cnt += 1
            return
        for s in dirs:
            if last is not None and all(a == -b for a, b in zip(s, last)):
                continue
            q = tuple(a + b for a, b in zip(pos, s))
            if q in Aset:
                continue
            rec(q, s, r - 1)

    rec((0,) * d, None, n)
    return cnt


if __name__ == '__main__':
    nmax = int(sys.argv[1]) if len(sys.argv) > 1 else 8
    # self-test against brute force
    for name, (a, A, e) in CLASSES.items():
        for n in (4, 6):
            p = loop_poly(n, a, A, e)
            for d in (3, 4, 5):
                if d < a:
                    continue
                b = brute(n, d, A, e)
                assert peval(p, d) == b, (name, n, d, peval(p, d), b)
    for n in (4, 6):
        p = loop_poly(n, 0, [], None)
        for d in (3, 4):
            assert peval(p, d) == brute(n, d, [], None)
    print('brute-force checks passed (n <= 6, d <= 5)')
    for n in range(4, nmax + 1, 2):
        print('L', n, loop_poly(n, 0, [], None))
        for name, (a, A, e) in CLASSES.items():
            print(name, n, loop_poly(n, a, A, e))
