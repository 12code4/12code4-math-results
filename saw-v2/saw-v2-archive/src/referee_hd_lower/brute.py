"""Unlumped DP over (position, last step) in Z^d: cross-check of counts.py."""
from collections import defaultdict
import sys
from counts import classes

def brute(d, n_max, R=(), e=None):
    Rs = {tuple(list(r) + [0] * (d - 3)) for r in R}
    dirs = []
    for a in range(d):
        for s in (1, -1):
            v = [0] * d; v[a] = s; dirs.append(tuple(v))
    o = tuple([0] * d)
    emv = None
    if e is not None:
        v = [0] * d; v[e[0]] = -e[1]; emv = tuple(v)
    f = {(o, None): 1}; out = [1]
    for k in range(1, n_max + 1):
        g = defaultdict(int); rem = n_max - k
        for (p, l), c in f.items():
            for v in dirs:
                if l is not None and all(a == -b for a, b in zip(v, l)):
                    continue
                q = tuple(a + b for a, b in zip(p, v))
                if q in Rs or sum(map(abs, q)) > rem:
                    continue
                g[(q, v)] += c
        f = g
        out.append(sum(c for (p, l), c in f.items() if p == o and l != emv))
    return out

if __name__ == '__main__':
    from counts import count_closed
    for d, n in [(3, 12), (4, 10), (5, 10), (6, 8)]:
        for k, (R, e) in list(classes().items()) + [('L', ((), None))]:
            a = brute(d, n, R, e); b = count_closed(d, n, R, e)
            assert a == b, (d, k, a, b)
        print('ok', d, n)
