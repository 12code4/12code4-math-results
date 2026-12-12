"""Validation of loopw.py:
 (a) resolvent equation of the Lemma-A edge Green function at z_c (d=3..6);
 (b) empty taboo: w(emptyset,b) == (2d-1)/(2d) [C(0) - C(e1)/(2d-1)]  (HSS (2.13)+(3.18));
 (c) subcritical z: Schur-complement loop weights vs brute-force NRW transfer sums in a box,
     for taboo sets taken from the real window automaton (d=3 k=6 and d=4 k=6 states).
"""
import sys, json, random, time
import numpy as np
import mpmath
from mpmath import mpf
sys.path.insert(0, '/mnt/project-files/saw-v2-checks/checker')
from green import Green, C_sub
from loopw import EdgeGreen, dirs_of, neg
from a2_automaton import build, taboo, allowed, vec

random.seed(1)


def brute(d, z, A, nmax, R):
    """sum over NRW loops at 0 avoiding A, by last step c: returns dict c -> L_c (float64)."""
    dirs = dirs_of(d)
    shape = (2 * R + 1,) * d
    cur = {c: np.zeros(shape) for c in dirs}
    o = (R,) * d
    mask = np.ones(shape)
    for y in A:
        mask[tuple(R + yi for yi in y)] = 0.0
    for c in dirs:
        if tuple(c) not in set(map(tuple, A)):
            cur[c][tuple(R + ci for ci in c)] = z
    L = {c: 0.0 for c in dirs}
    for n in range(2, nmax + 1):
        tot = sum(cur.values())
        new = {}
        for c in dirs:
            src = tot - cur[neg(c)]          # arrived by a != -c
            ax = [i for i in range(d) if c[i]][0]
            sh = np.roll(src, c[ax], axis=ax) * z
            # kill wrap-around (box is large enough that mass near boundary is negligible)
            new[c] = sh * mask
        cur = new
        for c in dirs:
            L[c] += cur[c][o]
    return L


def main():
    # (a)+(b)
    for d in (3, 4, 5, 6):
        g = Green(d, 8, nodes=40)
        zc = mpf(1) / (2 * d - 1)
        eg = EdgeGreen(d, zc, g.C, crad=mpf(10) ** -30)
        dirs = dirs_of(d)
        worst = 0
        for _ in range(60):
            a, b = random.choice(dirs), random.choice(dirs)
            x = tuple(random.randint(-2, 2) for _ in range(d))
            worst = max(worst, abs(eg.resolvent_residual(a, b, x)))
        for a in dirs:
            for b in dirs:
                for x in [tuple([0] * d), b, a, neg(a)]:
                    worst = max(worst, abs(eg.resolvent_residual(a, b, x)))
        w0 = eg.loop_weights([], [dirs[0]])[dirs[0]]
        hss = (mpf(2 * d - 1) / (2 * d)) * (g.C((0,) * d) - g.C((1,) + (0,) * (d - 1)) / (2 * d - 1))
        print(f'd={d}: max |resolvent residual| at z_c = {mpmath.nstr(worst, 3)};  w(empty) = {w0.mid().str(25)}  HSS closed form = {mpmath.nstr(hss, 25)}  diff = {mpmath.nstr(mpf(w0.mid().str(40, radius=False)) - hss, 3)}')
    # (c)
    for d, z, nmax, R, ns in ((3, 0.12, 70, 36, 12), (4, 0.06, 40, 20, 6)):
        order, _ = build(d, 6)
        zp = mpf(z) / (1 + (2 * d - 1) * mpf(z) ** 2)
        mpmath.mp.dps = 30
        cache = {}
        def Cs(key):
            if key not in cache:
                cache[key] = C_sub(key, zp)
            return cache[key]
        eg = EdgeGreen(d, mpf(z), Cs, crad=0)
        sample = [()] + random.sample(order[1:], ns)
        worst = 0
        t = time.time()
        for w in sample:
            A = taboo(w, d)
            steps = [vec(b, d) for b in allowed(w, d)]
            ws = eg.loop_weights(A, steps)
            L = brute(d, z, A, nmax, R)
            for b in steps:
                bf = 1 + sum(L[c] for c in dirs_of(d) if c != neg(b))
                mine = float(ws[b].mid().str(20, radius=False))
                worst = max(worst, abs(mine - bf) / bf)
        print(f'd={d} z={z}: subcritical pipeline vs brute force, {len(sample)} taboo sets: max rel diff {worst:.2e} ({time.time()-t:.0f}s)')


main()
