import sys, math, time, itertools, os
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from n5_branches_check import sc_sets, fac, is_k4e, tops_ok, layered_atoms

def divisors_f(f):
    items = list(f.items())
    out = [({}, 1)]
    for p, e in items:
        new = []
        for d, v in out:
            for k in range(e + 1):
                dd = dict(d)
                if k: dd[p] = k
                new.append((dd, v * p ** k))
        out = new
    return out

def gt_ok(X, refined=False, thr=(2, 3, 4, 5, 6)):
    """prime-level Tops: T_x | x, prod T | L, sorted T >= thr (refined: x/T <= M/theta)."""
    M = max(X)
    F = [fac(x) for x in X]
    lam = {}
    for f in F:
        for p, e in f.items():
            lam[p] = max(lam.get(p, 0), e)
    divs = [divisors_f(f) for f in F]
    n = len(X)
    used = [False] * len(thr)
    budget = dict(lam)

    def need(i, th):
        # minimal T value requirement
        if refined:
            return th * X[i] / M  # T >= th*x/M  <=> x/T <= M/th
        return th

    order = sorted(range(n), key=lambda i: len(divs[i]))

    def rec(k):
        if k == n:
            return True
        i = order[k]
        tried = set()
        for j, th in enumerate(thr):
            if used[j] or th in tried:
                continue
            tried.add(th)
            nd = need(i, th)
            # candidate divisors: minimal ones with value >= nd
            cands = [(d, v) for d, v in divs[i] if v >= nd - 1e-12]
            cands = [(d, v) for d, v in cands
                     if not any(v2 < v and v % v2 == 0 and v2 >= nd - 1e-12 for d2, v2 in cands)]
            used[j] = True
            for d, v in cands:
                if all(budget[p] >= e for p, e in d.items()):
                    for p, e in d.items():
                        budget[p] -= e
                    ok = rec(k + 1)
                    for p, e in d.items():
                        budget[p] += e
                    if ok:
                        used[j] = False
                        return True
            used[j] = False
        return False
    return rec(0)

if __name__ == "__main__":
    lo, hi = int(sys.argv[1]), int(sys.argv[2])
    t0 = time.time(); n = 0; bad = []; badr = []
    for M in range(lo, hi + 1):
        for X in sc_sets(M, 5):
            n += 1
            if not gt_ok(X):
                bad.append((M, X, is_k4e(X)))
                if not gt_ok(X, refined=True):
                    badr.append((M, X, is_k4e(X)))
    print(n, "sets; GT plain fails:", len(bad), "non-K4e:", [b for b in bad if not b[2]][:20])
    print("GT refined fails:", len(badr), "non-K4e:", [b for b in badr if not b[2]][:20])
    print("time", round(time.time() - t0, 1))
