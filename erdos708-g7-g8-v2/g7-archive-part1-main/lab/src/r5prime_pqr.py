"""U(A)=3 with three big primes p,q,r (eps*=1 each), beta=3, all 5 elements non-smooth
(the smooth cases are done by hand).  Small parts coarsened to PL types:
P (s=1), R2/R3/R5 (s a power of one small prime), X (s has >=2 small primes).
A pair fails PL (conservatively) iff it contains P or both have the same R type."""
import itertools, time
t0 = time.time()
Bs = [b for b in itertools.product((0, 1), repeat=3) if any(b)]
T = ['P', 'R2', 'R3', 'R5', 'X']
def bases(bs):
    out = []
    for K in itertools.combinations(range(5), 3):
        for perm in itertools.permutations(range(3)):
            if all(bs[K[i]][perm[i]] for i in range(3)):
                out.append(K); break
    return out
def sub(b, c): return b != c and all(b[i] <= c[i] for i in range(3))
fails = []; n = 0
for bm in itertools.combinations_with_replacement(range(len(Bs)), 5):
    bs = [Bs[i] for i in bm]
    if any(sum(b[i] for b in bs) < 2 for i in range(3)): continue
    Ks = bases(bs)
    if not Ks: continue
    Fs = [tuple(i for i in range(5) if i not in K) for K in Ks]
    for ts in itertools.product(range(5), repeat=5):
        if any(bm[k] == bm[k - 1] and ts[k] < ts[k - 1] for k in range(1, 5)): continue
        ok = True
        for i in range(5):
            if T[ts[i]] == 'P' and sum(bs[i]) < 2: ok = False; break
        if not ok: continue
        for i, j in itertools.combinations(range(5), 2):
            if bs[i] == bs[j] and (T[ts[i]] == 'P' or T[ts[j]] == 'P' or (ts[i] == ts[j] and T[ts[i]] != 'X')):
                ok = False; break
            for (a, c) in ((i, j), (j, i)):
                if T[ts[a]] == 'P' and sub(bs[a], bs[c]): ok = False   # b_c > b_a pure => ratio >= 7
        if not ok: continue
        n += 1
        def passes(F):
            u, v = F
            if 'P' in (T[ts[u]], T[ts[v]]): return False
            if ts[u] == ts[v] and T[ts[u]] != 'X': return False
            return True
        if not any(passes(F) for F in Fs):
            fails.append((bs, [T[t] for t in ts], Fs))
print("configs", n, "PL-failures", len(fails), f"[{time.time()-t0:.1f}s]")
import collections
print(collections.Counter(tuple(sorted(set(t for t in f[1] if t != "P"))) for f in fails))
