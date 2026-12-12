"""Abstract GT search for 5-sets whose big primes (>=7) carry <= 3 units in total.
Element = (b, s): b = exponent tuple over symbolic big primes, s = capped small vector
(a,b,c) for 2,3,5 with cap K=(3,2,2); value K means SAT (true exponent >= K)."""
import itertools, sys, time
K = (3, 2, 2)
PR = (2, 3, 5)
SVECS = [(a, b, c) for a in range(4) for b in range(3) for c in range(3)]

def sat(s, i): return s[i] == K[i]
def nnz(s): return sum(1 for x in s if x)
def exact_val(s):
    if any(sat(s, i) for i in range(3)): return None
    return 2 ** s[0] * 3 ** s[1] * 5 ** s[2]
def min_val(s): return 2 ** s[0] * 3 ** s[1] * 5 ** s[2]

PATTERNS = {  # name: (eps tuple, list of b tuples)
    'U0': ((), [()]),
    'U1:p': ((1,), [(0,), (1,)]),
    'U2:p2': ((2,), [(e,) for e in range(3)]),
    'U2:pq': ((1, 1), [(i, j) for i in range(2) for j in range(2)]),
    'U3:p3': ((3,), [(e,) for e in range(4)]),
    'U3:p2q': ((2, 1), [(i, j) for i in range(3) for j in range(2)]),
    'U3:pqr': ((1, 1, 1), [(i, j, k) for i in range(2) for j in range(2) for k in range(2)]),
}

def elem_ok(b, s):
    nb = sum(1 for x in b if x)
    if nb == 0:
        return nnz(s) >= 2 and any(sat(s, i) for i in range(3))
    if nb == 1:
        return s != (0, 0, 0)
    return True

def pair_ok(b1, s1, b2, s2):
    if b1 != b2:
        return True
    d = sum(1 for i in range(3) if s1[i] != s2[i] or (sat(s1, i) and sat(s2, i)))
    if d < 2:
        return False
    e1, e2 = exact_val(s1), exact_val(s2)
    if e1 is not None and min_val(s2) >= 2 * e1: return False
    if e2 is not None and min_val(s1) >= 2 * e2: return False
    return True

def bases(bs, eps):
    """all maximum sets of elements servable by distinct big units."""
    units = [pi for pi, e in enumerate(eps) for _ in range(e)]
    n = len(bs)
    best, out = 0, []
    for r in range(min(n, len(units)), -1, -1):
        for Kset in itertools.combinations(range(n), r):
            # matching check
            def match(i, used):
                if i == len(Kset): return True
                x = Kset[i]
                for u, pi in enumerate(units):
                    if u not in used and bs[x][pi] >= 1:
                        if match(i + 1, used | {u}): return True
                return False
            if match(0, frozenset()):
                out.append(Kset)
        if out:
            return r, out
    return 0, [()]

THR = {1: (2,), 2: (2, 3), 3: (2, 3, 4), 4: (2, 3, 4, 5), 5: (2, 3, 4, 5, 6)}
PKG = {}
def packages(s, th):
    key = (s, th)
    if key in PKG: return PKG[key]
    cands = []
    for a in range(min(s[0], 3) + 1):
        for b in range(min(s[1], 2) + 1):
            for c in range(min(s[2], 2) + 1):
                if 2 ** a * 3 ** b * 5 ** c >= th:
                    cands.append((a, b, c))
    mins = [v for v in cands if not any(w != v and all(w[i] <= v[i] for i in range(3)) for w in cands)]
    PKG[key] = mins
    return mins

def small_servable(svs, lam):
    m = len(svs)
    if m == 0: return True
    thr = THR[m]
    bud = list(lam)
    used = [False] * m
    def rec(k):
        if k == m: return True
        s = svs[k]
        for j in range(m):
            if used[j]: continue
            used[j] = True
            for pk in packages(s, thr[j]):
                if all(bud[i] >= pk[i] for i in range(3)):
                    for i in range(3): bud[i] -= pk[i]
                    ok = rec(k + 1)
                    for i in range(3): bud[i] += pk[i]
                    if ok:
                        used[j] = False
                        return True
            used[j] = False
        return False
    return rec(0)

def small_sc_ok(ss):
    for i in range(3):
        vals = [s[i] for s in ss]
        mx = max(vals)
        if mx == 0: continue
        if vals.count(mx) < 2: return False
    return True

def run(name):
    eps, blist = PATTERNS[name]
    t0 = time.time()
    fails, nconf = [], 0
    for bm in itertools.combinations_with_replacement(range(len(blist)), 5):
        bs = [blist[i] for i in bm]
        # big SC: each big prime max exponent = eps attained >= 2 times
        if any(sum(1 for b in bs if b[pi] == e) < 2 for pi, e in enumerate(eps)):
            continue
        beta, Bs = bases(bs, eps)
        Fs = [tuple(i for i in range(5) if i not in Kset) for Kset in Bs]
        ss = [None] * 5
        def dfs(k):
            nonlocal nconf
            if k == 5:
                if not small_sc_ok(ss): return
                nconf += 1
                lam = [max(s[i] for s in ss) for i in range(3)]
                if not any(small_servable([ss[i] for i in F], lam) for F in Fs):
                    fails.append((tuple(bs), tuple(ss), beta))
                return
            for s in SVECS:
                if k > 0 and bm[k] == bm[k - 1] and s < ss[k - 1]:
                    continue
                if not elem_ok(bs[k], s): continue
                if not all(pair_ok(bs[j], ss[j], bs[k], s) for j in range(k)): continue
                ss[k] = s
                # prune: some candidate F fully assigned & servable with current budgets
                lam = [max(ss[j][i] for j in range(k + 1)) for i in range(3)]
                if any(all(i <= k for i in F) and small_servable([ss[i] for i in F], lam) for F in Fs):
                    ss[k] = None
                    continue
                dfs(k + 1)
                ss[k] = None
        dfs(0)
    print(f"{name}: leaves(failing-candidate configs checked) {nconf}, GT failures {len(fails)} [{time.time()-t0:.1f}s]")
    return fails

if __name__ == "__main__":
    allf = {}
    for name in sys.argv[1:]:
        allf[name] = run(name)
        for f in allf[name][:12]:
            print("   ", f)
