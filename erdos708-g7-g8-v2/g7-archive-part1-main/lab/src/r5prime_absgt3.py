"""v3: v2 + (i) smooth elements (b=1) have value >= 101 (M >= 201): an element with exactly
one SAT coordinate p gets a lower bound on v_p, hence on lambda_p; (ii) exact-max-twice SC."""
import itertools, sys, time, math
from r5prime_absgt import (K, SVECS, sat, elem_ok, pair_ok, bases, small_servable, PATTERNS)
from r5prime_absgt2 import budget_lb
PR = (2, 3, 5)

def minexp(b, s):
    """lower bounds on exponents implied by value >= 101 for smooth elements."""
    lb = list(s)
    if any(b): return lb
    satc = [p for p in range(3) if sat(s, p)]
    if len(satc) == 1:
        p = satc[0]
        rest = 1
        for q in range(3):
            if q != p: rest *= PR[q] ** s[q]
        e = K[p]
        while PR[p] ** e * rest < 101: e += 1
        lb[p] = e
    return lb

def sc_exact_ok(ss):
    for p in range(3):
        if any(sat(s, p) for s in ss): continue
        vals = [s[p] for s in ss]; mx = max(vals)
        if mx and vals.count(mx) < 2: return False
    return True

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
                if not sc_exact_ok(ss): return
                lam = budget_lb(bs, ss)
                if lam is None: return
                mins = [minexp(bs[i], ss[i]) for i in range(5)]
                lam = [min(max(lam[p], max(m[p] for m in mins)), 5 * K[p]) for p in range(3)]
                nleaf += 1
                if not any(small_servable([ss[i] for i in F], lam) for F in Fs):
                    fails.append((tuple(bs), tuple(ss), beta, tuple(lam)))
                return
            for s in SVECS:
                if k > 0 and bm[k] == bm[k - 1] and s < ss[k - 1]: continue
                if not elem_ok(bs[k], s): continue
                if not all(pair_ok(bs[j], ss[j], bs[k], s) for j in range(k)): continue
                ss[k] = s
                lam = [max(max(ss[j][i], minexp(bs[j], ss[j])[i]) for j in range(k + 1)) for i in range(3)]
                lam = [min(l, 5 * K[i]) for i, l in enumerate(lam)]
                if any(all(i <= k for i in F) and small_servable([ss[i] for i in F], lam) for F in Fs):
                    ss[k] = None; continue
                dfs(k + 1); ss[k] = None
        dfs(0)
    print(f"{name}: leaves {nleaf}, GT failures {len(fails)} [{time.time()-t0:.1f}s]", flush=True)
    return fails

if __name__ == "__main__":
    for name in sys.argv[1:]:
        f = run(name)
        for x in f[:20]: print("   ", x)
