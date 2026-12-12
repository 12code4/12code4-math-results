"""Cross-class identity test for 3^3.4^2 with h = y (referee, 2026-11-28); imports nothing from the repository.

Identity (proved in notes/review-3334-W15-m3-2026-11-claude.md, finding 4): for every odd span W,
    B_W^{10}(x) = 2 B_W^{01}(x).
It rests on (a) the row structure of the lattice file (each row y holds one class, y mod 2; class 0 has exactly
one up-edge, class 1 exactly two), and (b) the point reflection sigma(x, y) = (1 - x, 1 - y) being an automorphism.
Part 1 checks (a) and (b) on the .lat file in a window.  Part 2 tests the identity on certificate files:
for W < Wmax, the exact intervals 2 [lo01, hi01] and [lo10, hi10] must intersect; for W = Wmax (LOW lines, lower
bounds from two different lean tables) the relative difference 2 lo01 / lo10 - 1 is reported.
Usage: python3 rot_check.py LATFILE CERT [CERT ...]
"""
import sys
from fractions import Fraction as F


def lattice(fn, R=12):
    t = open(fn).read().split()
    N, C = int(t[0]), int(t[1])
    p = 2
    cls = []
    for c in range(C):
        px, py, d = int(t[p]), int(t[p + 1]), int(t[p + 2])
        nb = [(int(t[p + 3 + 2 * k]), int(t[p + 4 + 2 * k])) for k in range(d)]
        cls.append(((px, py), nb))
        p += 3 + 2 * d
    V, E = {}, set()
    for c, ((px, py), nb) in enumerate(cls):
        for a in range(-R, R + 1):
            for b in range(-R, R + 1):
                v = (px + N * a, py + N * b)
                V[v] = c
                for dx, dy in nb:
                    E.add((v, (v[0] + dx, v[1] + dy)))
    return N, C, cls, V, E


def main():
    latf, certs = sys.argv[1], sys.argv[2:]
    N, C, cls, V, E = lattice(latf)
    assert C == 2
    # symmetric edge set
    inner = lambda v: abs(v[0]) <= 8 and abs(v[1]) <= 8
    ok_sym = all(((b, a) in E) for (a, b) in E if inner(a))
    # rows: class of every vertex = y mod 2
    ok_rows = all(c == (v[1] % 2) for v, c in V.items())
    ups = [sorted(d for d in nb if d[1] > 0) for (_, nb) in cls]
    sig = lambda v: (1 - v[0], 1 - v[1])
    ok_vert = all(sig(v) in V and V[sig(v)] == 1 - c for v, c in V.items() if inner(v))
    ok_edge = all((sig(a), sig(b)) in E for (a, b) in E if inner(a))
    print(f'# lattice {latf}: N={N} C={C}; edge set symmetric: {ok_sym}; row y holds class y mod 2: {ok_rows}; '
          f'up-edges class 0 {ups[0]}, class 1 {ups[1]}')
    print(f'# sigma(x,y) = (1-x, 1-y): vertices -> vertices with class swap: {ok_vert}; edges -> edges: {ok_edge}')
    assert ok_sym and ok_rows and ok_vert and ok_edge and len(ups[0]) == 1 and len(ups[1]) == 2
    for fn in certs:
        lo, hi, low = {}, {}, {}
        for line in open(fn):
            t = line.split()
            if t and t[0] == 'CERT':
                k = (int(t[1]), int(t[2]), int(t[3]))
                plo, phi, chi, th = (F(float.fromhex(s)) for s in t[4:8])
                lo[k], hi[k] = plo, phi + chi * th / (1 - th)
            elif t and t[0] == 'LOW':
                low[(int(t[1]), int(t[2]), int(t[3]))] = F(float.fromhex(t[4]))
        Wmax = max(k[1] for k in low)
        n = bad = 0
        worst = 0.0
        for W in range(1, Wmax, 2):
            a, b = (0, W, 1), (1, W, 0)
            n += 1
            meet = max(2 * lo[a], lo[b]) <= min(2 * hi[a], hi[b])
            bad += not meet
            mid01, mid10 = (lo[a] + hi[a]), (lo[b] + hi[b]) / 2
            worst = max(worst, abs(float(mid01 / mid10) - 1))
        out = f'{fn.split("/")[-1]}: odd W < {Wmax}: {n} pairs, intervals 2[lo01,hi01] and [lo10,hi10] intersect: {n - bad}/{n}; max |2 mid01/mid10 - 1| = {worst:.2e}'
        if Wmax % 2 == 1:
            a, b = (0, Wmax, 1), (1, Wmax, 0)
            out += f'; top W={Wmax} LOW: 2 lo01/lo10 - 1 = {float(2 * low[a] / low[b] - 1):.2e}'
        print(out)


main()
