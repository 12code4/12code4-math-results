"""Referee (independent) counts of NBW closed walks on Z^d with taboo + end constraint.

Lumped transfer DP: axes 1,2,3 are 'fixed' (carry x, y, e); the d-3 remaining axes are
'free' and lumped under signed permutations.  State = (c1,c2,c3, P, last) where P is the
sorted tuple of |coord| > 0 on free axes and last describes the last step:
  None (start) | ('F', axis, sign) | ('f', u, away)  (free axis now at |u|, away=True if |coord| grew).
f[state] = number of walks (exactly, Python ints) ending in that orbit.
"""
from collections import defaultdict

def count_closed(d, n_max, R=(), e=None):
    """N_n, n=0..n_max: NBW closed walks 0->0 of length n avoiding positions in R
    (tuples on fixed axes, free coords 0), whose last step is not -e (e = (axis,sign)) if given."""
    assert d >= 3
    nf = d - 3
    Rset = set(R)
    start = ((0, 0, 0), (), None)
    f = {start: 1}
    out = [1] + [0] * n_max
    for k in range(1, n_max + 1):
        g = defaultdict(int)
        rem = n_max - k  # steps left after this one; need L1 <= rem
        for (c, P, last), cnt in f.items():
            # fixed-axis moves
            for ax in range(3):
                for s in (1, -1):
                    if last is not None and last[0] == 'F' and last[1] == ax and last[2] == -s:
                        continue
                    c2 = list(c); c2[ax] += s; c2 = tuple(c2)
                    if not P and c2 in Rset:
                        continue
                    if sum(map(abs, c2)) + sum(P) > rem:
                        continue
                    g[(c2, P, ('F', ax, s))] += cnt
            # free-axis moves
            base = sum(map(abs, c)) + sum(P)
            if base + 1 <= rem or True:
                # group P values
                vals = {}
                for v in P:
                    vals[v] = vals.get(v, 0) + 1
                nzero = nf - len(P)
                # away from zero on zero axes
                if nzero > 0 and base + 1 <= rem:
                    m = 2 * nzero
                    if last is not None and last[0] == 'f' and last[1] == 0 and not last[2]:
                        m -= 1
                    if m > 0:
                        P2 = tuple(sorted(P + (1,)))
                        g[(c, P2, ('f', 1, True))] += cnt * m
                for v, mv in vals.items():
                    # away: v -> v+1
                    if base + 1 <= rem:
                        m = mv
                        if last is not None and last[0] == 'f' and last[1] == v and not last[2]:
                            m -= 1
                        if m > 0:
                            L = list(P); L.remove(v); L.append(v + 1)
                            g[(c, tuple(sorted(L)), ('f', v + 1, True))] += cnt * m
                    # toward: v -> v-1
                    if base - 1 <= rem:
                        m = mv
                        if last is not None and last[0] == 'f' and last[1] == v and last[2]:
                            m -= 1
                        if m > 0:
                            L = list(P); L.remove(v)
                            if v - 1 > 0:
                                L.append(v - 1)
                            P2 = tuple(sorted(L))
                            # position may land in R only if P2 empty; c unchanged, c not in R
                            if not P2 and c in Rset:
                                continue
                            g[(c, P2, ('f', v - 1, False))] += cnt * m
        f = g
        tot = 0
        for (c, P, last), cnt in f.items():
            if c == (0, 0, 0) and not P:
                if e is not None and last is not None and last[0] == 'F' and last[1] == e[0] and last[2] == -e[1]:
                    continue
                tot += cnt
        out[k] = tot
    return out

# transition classes: (R, e) with x,y unit vectors; R = {-y, -x-y}
def vec(ax, s):
    v = [0, 0, 0]; v[ax] = s; return tuple(v)
def add(a, b):
    return tuple(i + j for i, j in zip(a, b))
def neg(a):
    return tuple(-i for i in a)

def classes():
    X1 = vec(0, 1); X2 = vec(1, 1)
    def R(x, y):
        return (neg(y), neg(add(x, y)))
    return {
        'SS':     (R(X1, X1), (0, 1)),
        'ST':     (R(X1, X1), (1, 1)),
        'TS':     (R(X1, X2), (1, 1)),
        'TT_x':   (R(X1, X2), (0, 1)),
        'TT_-x':  (R(X1, X2), (0, -1)),
        'TT_new': (R(X1, X2), (2, 1)),
    }

def all_counts(d, n_max):
    res = {k: count_closed(d, n_max, R, e) for k, (R, e) in classes().items()}
    res['L'] = count_closed(d, n_max)
    return res

if __name__ == '__main__':
    import sys
    d = int(sys.argv[1]); n = int(sys.argv[2])
    for k, v in all_counts(d, n).items():
        print(k, v)
