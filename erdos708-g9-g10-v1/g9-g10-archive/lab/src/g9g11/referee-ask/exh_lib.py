# exact h(A, I) by branch and bound (copied unchanged from referee-coinc/exact_h_test.py, Entry 286-R)
def factor(x):
    f = {}
    q = 2
    while q * q <= x:
        while x % q == 0:
            f[q] = f.get(q, 0) + 1; x //= q
        q += 1
    if x > 1: f[x] = f.get(x, 0) + 1
    return f

def exact_h(A, s, M, cap):
    """least |B|, B subset of [s, s+M-1], prod A | prod B; returns cap+1 if more than cap."""
    need = {}
    for a in A:
        for p, e in factor(a).items(): need[p] = need.get(p, 0) + e
    primes = sorted(need)
    vecs = []
    for y in range(s, s + M):
        v = []
        for p in primes:
            c = 0; z = y
            while z % p == 0: z //= p; c += 1
            v.append(min(c, need[p]))
        if any(v): vecs.append(tuple(v))
    best = [cap + 1]
    def lb(deficit):
        # each element adds at most max exponent per prime
        r = 0
        for i, d in enumerate(deficit):
            if d > 0:
                mx = max(v[i] for v in vecs)
                if mx == 0: return 10**9
                r = max(r, -(-d // mx))
        return r
    def rec(deficit, used, depth):
        # used = elements chosen or excluded in this branch (an element tried as a sibling earlier is excluded
        # afterwards: every solution containing it was already explored), so each subset is visited once
        if all(d <= 0 for d in deficit):
            best[0] = min(best[0], depth); return
        if depth + lb(deficit) >= best[0]: return
        # branch on the prime with the largest deficit: some chosen element must contain it
        i = max(range(len(deficit)), key=lambda j: deficit[j])
        tried = []
        for k, v in enumerate(vecs):
            if k in used or v[i] == 0: continue
            nd = [max(0, d - x) for d, x in zip(deficit, v)]
            used.add(k); rec(nd, used, depth + 1)
            tried.append(k)            # stays in used: excluded for the later siblings
            if best[0] <= depth + 1: break
        for k in tried: used.discard(k)
    rec([need[p] for p in primes], set(), 0)
    return best[0]

