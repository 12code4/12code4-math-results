"""Refine the coarse PL failures of pqr.py: there every non-pure element is r'-pure for one
small prime r'.  Give r'-pure elements an exponent k (k=4 means >=4 for r'=2, k=3 means >=3
for r'=3,5), use exact PL budget conditions, and the nesting size constraint
(b' = b*(big primes), primes >= 7, 11, 13 in index order): s_b > (b'/b) * s_b' / 2."""
import itertools, time
t0 = time.time()
Bs = [b for b in itertools.product((0, 1), repeat=3) if any(b)]
PLB = (7, 11, 13)
def bases(bs):
    out = []
    for K in itertools.combinations(range(5), 3):
        for perm in itertools.permutations(range(3)):
            if all(bs[K[i]][perm[i]] for i in range(3)):
                out.append(K); break
    return out
def sub(b, c): return b != c and all(b[i] <= c[i] for i in range(3))
fails = []; n = 0
for rp, kmax in ((2, 4), (3, 3), (5, 3)):
    for bm in itertools.combinations_with_replacement(range(len(Bs)), 5):
        bs = [Bs[i] for i in bm]
        if any(sum(b[i] for b in bs) < 2 for i in range(3)): continue
        Ks = bases(bs)
        if not Ks: continue
        Fs = [tuple(i for i in range(5) if i not in K) for K in Ks]
        for ks in itertools.product(range(kmax + 1), repeat=5):   # k=0 means pure (s=1)
            if any(bm[k] == bm[k - 1] and ks[k] < ks[k - 1] for k in range(1, 5)): continue
            if any(ks[i] == 0 and sum(bs[i]) < 2 for i in range(5)): continue
            ok = True
            for i, j in itertools.combinations(range(5), 2):
                if bs[i] == bs[j]: ok = False; break      # same b: both pure / both r'-pure impossible
                for a, c in ((i, j), (j, i)):
                    if sub(bs[a], bs[c]):
                        R = 1
                        for t in range(3):
                            if bs[c][t] > bs[a][t]: R *= PLB[t]
                        sa_max = None if ks[a] == kmax else rp ** ks[a]   # top class unbounded
                        if sa_max is not None and not (2 * sa_max > R * rp ** ks[c]):
                            ok = False
                if not ok: break
            if not ok: continue
            n += 1
            lam = max(ks)
            def passes(F):
                u, v = F
                if ks[u] == 0 or ks[v] == 0: return False
                if rp in (3, 5): return lam >= 2
                return lam >= 3 and not (ks[u] == 1 and ks[v] == 1)
            if not any(passes(F) for F in Fs):
                fails.append((rp, bs, ks))
print("configs", n, "failures", len(fails), f"[{time.time()-t0:.1f}s]")
for f in fails[:40]: print("  ", f)
