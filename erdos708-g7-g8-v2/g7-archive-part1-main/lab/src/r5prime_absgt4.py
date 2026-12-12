"""v4: v3 + cross-class size constraint: if b' | b with b/b' >= R (big primes p>=7, and
WLOG the 2nd symbolic prime >= 11, 3rd >= 13), then s' > R*s/2 (checked when s' exact)."""
import itertools, sys, time
import r5prime_absgt3 as absgt3
from r5prime_absgt import (K, SVECS, sat, elem_ok, pair_ok, bases, small_servable, PATTERNS, exact_val, min_val)
from r5prime_absgt2 import budget_lb
from r5prime_absgt3 import minexp, sc_exact_ok
PLB = (7, 11, 13)

def cross_ok(b1, s1, b2, s2):
    for (b, s, bb, ss) in ((b1, s1, b2, s2), (b2, s2, b1, s1)):
        if b != bb and all(bb[i] <= b[i] for i in range(len(b))):
            R = 1
            for i in range(len(b)): R *= PLB[i] ** (b[i] - bb[i])
            e = exact_val(ss)
            if e is not None and not (2 * e > R * min_val(s)):
                return False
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
                if not all(pair_ok(bs[j], ss[j], bs[k], s) and cross_ok(bs[j], ss[j], bs[k], s) for j in range(k)): continue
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
        for x in f[:25]: print("   ", x)
