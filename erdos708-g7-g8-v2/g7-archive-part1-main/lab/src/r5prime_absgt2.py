"""Abstract GT search, v2: budgets lower-bounded via forced distinctness of SAT values.
Element = (b, s); s capped at K=(3,2,2) (value K = SAT, i.e. exponent >= K)."""
import itertools, sys, time
from r5prime_absgt import (K, SVECS, sat, elem_ok, pair_ok, bases, small_servable, PATTERNS)

def budget_lb(bs, ss):
    """per-coordinate lower bound on lambda_p (capped at a useful max)."""
    n = len(ss); lam = []
    for p in range(3):
        satpts = [i for i in range(n) if sat(ss[i], p)]
        mx_exact = max([ss[i][p] for i in range(n)] + [0])
        if not satpts:
            lam.append(mx_exact); continue
        # must-differ graph among SAT points (same b, too few other differences)
        adj = {i: set() for i in satpts}
        for i, j in itertools.combinations(satpts, 2):
            if bs[i] != bs[j]: continue
            d = sum(1 for q in range(3) if q != p and
                    (ss[i][q] != ss[j][q] or (sat(ss[i], q) and sat(ss[j], q))))
            if d < 2:
                adj[i].add(j); adj[j].add(i)
        # SC: top value shared by >= 2 non-adjacent SAT points
        if not any(j not in adj[i] for i, j in itertools.combinations(satpts, 2)):
            return None
        # chromatic number (tiny graph), the top class must have size >= 2
        best = None
        pts = satpts
        for k in range(1, len(pts) + 1):
            for col in itertools.product(range(k), repeat=len(pts)):
                if len(set(col)) != k: continue
                if any(col[a] == col[b] for a in range(len(pts)) for b in adj[pts[a]] and [] or []):
                    pass
                ok = all(col[a] != col[pts.index(b)] for a in range(len(pts)) for b in adj[pts[a]])
                if ok and col.count(k - 1) >= 2:
                    best = k; break
            if best: break
        lam.append(K[p] + best - 1)
    return [min(l, 5 * K[p]) for p, l in enumerate(lam)]

def run(name):
    eps, blist = PATTERNS[name]
    t0 = time.time(); fails = []; nleaf = 0
    for bm in itertools.combinations_with_replacement(range(len(blist)), 5):
        bs = [blist[i] for i in bm]
        if any(sum(1 for b in bs if b[pi] == e) < 2 for pi, e in enumerate(eps)):
            continue
        beta, Bs = bases(bs, eps)
        Fs = [tuple(i for i in range(5) if i not in Kset) for Kset in Bs]
        ss = [None] * 5
        def dfs(k):
            nonlocal nleaf
            if k == 5:
                lam = budget_lb(bs, ss)
                if lam is None: return
                nleaf += 1
                if not any(small_servable([ss[i] for i in F], lam) for F in Fs):
                    fails.append((tuple(bs), tuple(ss), beta, tuple(lam)))
                return
            for s in SVECS:
                if k > 0 and bm[k] == bm[k - 1] and s < ss[k - 1]: continue
                if not elem_ok(bs[k], s): continue
                if not all(pair_ok(bs[j], ss[j], bs[k], s) for j in range(k)): continue
                ss[k] = s
                lam = [max(ss[j][i] for j in range(k + 1)) for i in range(3)]
                if any(all(i <= k for i in F) and small_servable([ss[i] for i in F], lam) for F in Fs):
                    ss[k] = None; continue
                dfs(k + 1); ss[k] = None
        dfs(0)
    print(f"{name}: leaves {nleaf}, GT failures {len(fails)} [{time.time()-t0:.1f}s]")
    return fails

if __name__ == "__main__":
    for name in sys.argv[1:]:
        f = run(name)
        for x in f[:15]: print("   ", x)
