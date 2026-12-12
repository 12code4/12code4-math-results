"""pt_lattice_ref.py -- independent small-k reference for pt_lattice.c (plain PT, no policy).

(Opus, 2026-10-15.)  Written separately from the C code: a state is the tuple of remembered vertex
positions (oldest first) relative to the current vertex plus the current vertex's class; trimming pops
the oldest vertex while len(state) + dist(current, oldest) > k (dist by BFS on the periodic graph).
Note len(state) = number of remembered vertices other than the current one = #steps of the C suffix.
The bound is the spectral radius of the transfer matrix, computed by power iteration and certified by an
exact rational Collatz-Wielandt ratio over states reachable from the roots (fractions.Fraction).
Usage: python pt_lattice_ref.py lattices/4-8-8.lat K
"""
import sys
from fractions import Fraction


def load(path):
    with open(path) as f:
        it = iter(f.read().split())
    N, V = int(next(it)), int(next(it))
    cls, nb = {}, []
    for c in range(V):
        x, y, d = int(next(it)), int(next(it)), int(next(it))
        cls[(x, y)] = c
        nb.append([(int(next(it)), int(next(it))) for _ in range(d)])
    rep = sorted(cls, key=cls.get)
    return N, cls, nb, rep


def main(path, k):
    N, cls, nb, rep = load(path)
    ci = lambda x, y: cls[(x % N, y % N)]
    dist_cache = {}

    def dist(c, dx, dy):
        if c not in dist_cache:
            x0, y0 = rep[c]; D = {(0, 0): 0}; q = [(0, 0)]
            for p in q:
                if D[p] >= k:
                    continue
                for (ex, ey) in nb[ci(x0 + p[0], y0 + p[1])]:
                    r = (p[0] + ex, p[1] + ey)
                    if r not in D:
                        D[r] = D[p] + 1; q.append(r)
            dist_cache[c] = D
        return dist_cache[c].get((dx, dy), 10 ** 9)

    def children(st):
        c, mem = st
        x0, y0 = rep[c]
        out = []
        for (ex, ey) in nb[c]:
            if (ex, ey) in mem:
                continue
            nc = ci(x0 + ex, y0 + ey)
            m = [(px - ex, py - ey) for (px, py) in mem] + [(-ex, -ey)]
            while m and len(m) + dist(nc, m[0][0], m[0][1]) > k:
                m.pop(0)
            out.append((nc, tuple(m)))
        return out

    idx, states, rows = {}, [], []
    for c in range(len(rep)):
        st = (c, ())
        idx[st] = len(states); states.append(st)
    i = 0
    while i < len(states):
        row = []
        for ch in children(states[i]):
            if ch not in idx:
                idx[ch] = len(states); states.append(ch)
            row.append(idx[ch])
        rows.append(row); i += 1
    n = len(states)
    v = [1.0] * n
    lam = 0
    for _ in range(3000):
        w = [v[i] + sum(v[j] for j in rows[i]) for i in range(n)]
        mx = max(w); v = [t / mx for t in w]; lam = mx - 1
    x = [int(t * 2 ** 40) + 1 for t in v]
    best = max(Fraction(sum(x[j] for j in rows[i]), x[i]) for i in range(n))
    print("ref %s k %d states %d lam_float %.10f certified <= %.10f" % (path, k, n, lam, float(best)))


if __name__ == "__main__":
    main(sys.argv[1], int(sys.argv[2]))
