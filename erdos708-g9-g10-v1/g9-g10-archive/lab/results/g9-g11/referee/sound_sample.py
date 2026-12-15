"""Soundness spot-check of ref_hmax's pruning: for sampled representatives compute max_I h (C, max
mode), then evaluate exact h on random actual windows by an independent ILP (scipy/HiGHS) and on
the reported worst residue tuple; require h(window) <= maxh everywhere and equality somewhere."""
import random, subprocess, sys, numpy as np
from scipy.optimize import milp, LinearConstraint, Bounds
random.seed(int(sys.argv[1]) if len(sys.argv) > 1 else 0)
files = sys.argv[2:]
if __name__ != "__main__": files = []


def vp(x, p):
    c = 0
    while x % p == 0:
        x //= p; c += 1
    return c


def h_ilp(e, x, M):
    P = sorted(e)
    els = [t for t in range(x + 1, x + M + 1) if any(t % p == 0 for p in P)]
    V = np.array([[min(vp(t, p), e[p]) for p in P] for t in els], dtype=float)
    r = milp(c=np.ones(len(els)), constraints=LinearConstraint(V.T, lb=[e[p] for p in P], ub=np.inf),
             integrality=np.ones(len(els)), bounds=Bounds(0, 1))
    assert r.status == 0
    return int(round(r.fun))


if __name__ == "__main__":
    tot = bad = 0
    for spec in files:
        fn, k, W = spec.split(":"); k, W = int(k), int(W)
        sets = random.sample([l for l in open(fn) if l.strip()], k)
        out = subprocess.run(["./ref_hmax_m", "0", "max"], input="".join(sets), capture_output=True, text=True).stdout.strip().split("\n")
        hist = {}
        for s, line in zip(sets, out):
            A = list(map(int, s.split())); M = max(A)
            mh = int(line.split("maxh=")[1].split()[0])
            e = {}
            for a in A:
                for p in (2, 3, 5, 7, 11, 13):
                    v = vp(a, p)
                    if v: e[p] = e.get(p, 0) + v
            best = 0
            # worst residue tuple -> CRT -> try lifts; max over lifts must equal maxh
            rs = [tuple(map(int, t.split(":"))) for t in line.split(" res ")[1].split()]
            x0, mod = 0, 1
            for p, r_, m in rs:
                k_ = ((r_ - x0) * pow(mod, -1, m)) % m; x0, mod = x0 + mod * k_, mod * m
            att = max(h_ilp(e, x0 + j * mod + mod * 10 ** 6, M) for j in range(12))
            if att != mh: print("NOT ATTAINED", A, mh, att)
            if att > mh: bad += 1
            for _ in range(W):
                x = random.randrange(10 ** 25)
                h = h_ilp(e, x, M); best = max(best, h); tot += 1
                if h > mh:
                    bad += 1; print("VIOLATION", A, "x", x, "h", h, "maxh", mh)
            hist[(mh, best)] = hist.get((mh, best), 0) + 1
            print("  set M=%d maxh=%d attained=%d best_random=%d" % (M, mh, att, best), flush=True)
        print(fn, "sets", k, "windows/set", W, "(maxh, best random h) counts:", sorted(hist.items()))
    print("random windows", tot, "violations", bad)
