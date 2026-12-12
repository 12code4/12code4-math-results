# Referee (2026-12-09): randomized search for a genuine piece-SDR failure (Hall violator), independent of cert2g.
# For (n, M): GS(M;2n-2) by the literal definition, hard pieces by part2 Sec. dpieces (beta = least divisor > tau, c = a/beta,
# c hard iff c > tau). Random A subset of GS with |A| <= n, biased towards elements sharing small values; random windows
# (random starts and starts just after a multiple of a chosen piece). Max bipartite matching instances -> multiples in I.
# A failure (matching < #instances) is a genuine violator: the piece-SDR hypothesis of Cor. dreduce fails at (n, M).
# usage: python3 -I falsify_ref.py SEED TRIALS n:M [n:M ...]
import sys, random
from math import gcd
seed, trials = int(sys.argv[1]), int(sys.argv[2])
cells = [tuple(int(x) for x in a.split(':')) for a in sys.argv[3:]]
def factor(x):
    fs = []; p = 2
    while p * p <= x:
        while x % p == 0: fs.append(p); x //= p
        p += 1
    if x > 1: fs.append(x)
    return fs
def divisors(x):
    ds = [1]; fs = factor(x); i = 0
    while i < len(fs):
        p = fs[i]; e = 0
        while i < len(fs) and fs[i] == p: e += 1; i += 1
        ds = [d * p ** k for d in ds for k in range(e + 1)]
    return sorted(ds)
def isprime(x): return x >= 2 and len(factor(x)) == 1
def packable(d, M, r):
    for x in divisors(d):
        y = d // x
        if x > y: continue
        comps = sorted([t for t in (x, y) if t > 1 and not isprime(t)], reverse=True)
        if all(M // q >= r + i + 1 for i, q in enumerate(comps)): return True
    return False
def pieces(a, M, n):
    b = min(d for d in divisors(a) if 2 * n * d > M); c = a // b
    return [b] + ([c] if 2 * n * c > M else [])
def match(inst, lo, M):
    # Kuhn's algorithm; right side = integers in [lo, lo+M-1]
    owner = {}
    def mult(p):
        f = -(-lo // p) * p
        return range(f, lo + M, p)
    def aug(i, seen):
        for t in mult(inst[i]):
            if t in seen: continue
            seen.add(t)
            if t not in owner or aug(owner[t], seen): owner[t] = i; return True
        return False
    sys.setrecursionlimit(10000)
    return sum(1 for i in range(len(inst)) if aug(i, set()))
rng = random.Random(seed)
for (n, M) in cells:
    r = 2 * n - 2
    GS = [d for d in range(2, M + 1) if not packable(d, M, r)]
    P = {a: pieces(a, M, n) for a in GS}
    small = sorted({p for a in GS for p in P[a] if p < 2 * n})
    allv = sorted({p for a in GS for p in P[a] if 2 * n * p > M})
    worst = None; fails = 0
    for t in range(trials):
        pool = small if rng.random() < 0.5 else allv
        W = rng.sample(pool, min(len(pool), rng.randint(1, 5))) if pool else []
        pref = [a for a in GS if any(p % w == 0 for p in P[a] for w in W)]
        rng.shuffle(pref)
        A = pref[: rng.randint(1, n)]
        rest = [a for a in GS if a not in A]; rng.shuffle(rest)
        A += rest[: max(0, rng.randint(0, n) - len(A))]
        A = A[:n]
        inst = [p for a in A for p in P[a] if 2 * n * p > M]
        if not inst: continue
        piv = rng.choice(inst)
        lo = rng.choice([rng.randint(1, 10 ** 7), piv * rng.randint(1, 10 ** 4) + 1, rng.randint(1, M)])
        m = match(inst, lo, M)
        if m < len(inst):
            fails += 1
            if worst is None: worst = (sorted(A), lo, len(inst), m)
    print('n=%d M=%d |GS|=%d small=%d trials=%d failures=%d first=%s' % (n, M, len(GS), len(small), trials, fails, worst))
    sys.stdout.flush()
