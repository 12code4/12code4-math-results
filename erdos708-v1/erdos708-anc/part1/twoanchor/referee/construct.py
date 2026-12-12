# Referee's own implementation of the two-anchor construction (note + paper Part I definitions).
import random, sys, math
from math import gcd, isqrt, prod
from fractions import Fraction as Fr
sys.setrecursionlimit(10000)

LIM = 200_000
SPF = list(range(LIM + 1))
for i in range(2, isqrt(LIM) + 1):
    if SPF[i] == i:
        for j in range(i * i, LIM + 1, i):
            if SPF[j] == j: SPF[j] = i

def factor(a):
    f = {}
    while a > 1:
        p = SPF[a]; f[p] = f.get(p, 0) + 1; a //= p
    return f

def divisors(a):
    ds = [1]
    for p, e in factor(a).items():
        ds = [d * p**k for d in ds for k in range(e + 1)]
    return sorted(ds)

def is_medium(v, n, M):  # Y/2 < v <= Y, Y = M/n
    return 2 * n * v > M and n * v <= M

def pairs_of(a, n, M):
    return [(u, a // u) for u in divisors(a) if u * u <= a and (a // u) * n <= M]

def classify(a, n, M, pairmode="maxu", target=None, rng=None):
    f = factor(a); P = max(f)
    if P * n > M:  # prime > Y
        return ("1", P, a // P)
    prs = pairs_of(a, n, M)
    if prs:
        if pairmode == "maxu": pr = prs[-1]
        elif pairmode == "minu": pr = prs[0]
        elif pairmode == "random": pr = rng.choice(prs)
        elif pairmode == "target":
            cand = [q for q in prs if target in q]
            pr = cand[-1] if cand else prs[-1]
        return ("2", pr)
    d = next(x for x in divisors(a) if x > n)
    p = SPF[d]; u = d // p; c = a // d
    assert d * n > M and p <= u <= c < n and u * u >= d and u <= M // d, (a, n, M, d)
    return ("3", d, c)

def mults(v, X, M):
    first = ((X + 1 + v - 1) // v) * v
    return range(first, X + M + 1, v)

def dominant_values(S, cls, n, M):
    out = []
    c2 = [a for a in S if cls[a][0] == "2"]
    for a in S:
        k = cls[a]
        if k[0] == "2" and k[1][0] == k[1][1] and is_medium(k[1][0], n, M):
            v = k[1][0]
            if all(v in cls[b][1] for b in c2): out.append(v)
    return out

def choose_anchors(A, cls, n, M, X, rng):
    C = {a: list(mults(a, X, M)) for a in A}
    def sdr(z1, z2):
        for p1 in C[z1]:
            for p2 in C[z2]:
                if p1 != p2: return (p1, p2)
        return None
    dom = dominant_values(A, cls, n, M)
    assert len(dom) <= 1
    if dom:
        v = dom[0]; z1 = v * v
        others = [a for a in A if a != z1]; rng.shuffle(others)
        for z2 in others:
            s = sdr(z1, z2)
            if s: return ("i", z1, z2, s, "R1")
        return riding(z1, others[0], C, X, M, "R1")
    Sq = [a for a in A if cls[a][0] == "2" and cls[a][1][0] == cls[a][1][1] and is_medium(cls[a][1][0], n, M)]
    W = set()
    if len(Sq) <= 3:
        for a in Sq:
            v = cls[a][1][0]
            cand = [b for b in A if cls[b][0] == "2" and v not in cls[b][1]]
            assert cand
            W.add(rng.choice(cand))
    P = [a for a in A if a not in W]; rng.shuffle(P)
    for i in range(len(P)):
        for j in range(i + 1, len(P)):
            s = sdr(P[i], P[j])
            if s: return ("i", P[i], P[j], s, "R2")
    return riding(P[0], P[1], C, X, M, "R2")

def riding(z1, z2, C, X, M, tag):
    assert C[z1] == C[z2] and len(C[z1]) == 1
    p = C[z1][0]
    assert 2 * z1 > M and 2 * z2 > M and z2 % z1 != 0 and z1 % z2 != 0
    g = gcd(z2, p // z1); assert g > 1
    l = SPF[g] if g <= LIM else min(factor_big(g))
    assert (z1 * l) and p % (z1 * l) == 0
    r = z2 // l
    p2 = next(t for t in mults(r, X, M) if t != p)
    return ("ii", z1, z2, (p, p2), tag, l)

def factor_big(g):
    out = []; d = 2
    while d * d <= g:
        while g % d == 0: out.append(d); g //= d
        d += 1
    if g > 1: out.append(g)
    return out

def kuhn(jobs, adj):
    match_pos = {}; match_job = [None] * len(jobs)
    def try_job(j, seen):
        for t in adj[j]:
            if t in seen: continue
            seen.add(t)
            if t not in match_pos or try_job(match_pos[t], seen):
                match_pos[t] = j; match_job[j] = t
                return True
        return False
    for j in range(len(jobs)):
        try_job(j, set())
    return match_job

def run(A, X, pairmode="maxu", target=None, rng=None, check_slack=False):
    A = sorted(set(A)); n = len(A); M = max(A)
    assert n >= 15 and M >= n * n and min(A) >= 2
    rng = rng or random.Random(0)
    cls = {a: classify(a, n, M, pairmode, target, rng) for a in A}
    anc = choose_anchors(A, cls, n, M, X, rng)
    placed = {}  # position -> list of factors
    def put(t, f):
        placed.setdefault(t, []).append(f)
    if anc[0] == "i":
        _, z1, z2, (p1, p2), tag = anc
        put(p1, z1); put(p2, z2); F = {p1, p2}
    else:
        _, z1, z2, (p, p2), tag, l = anc
        put(p, z1); put(p, l); put(p2, z2 // l); F = {p, p2}
    assert len(F) == 2
    Ap = [a for a in A if a not in (z1, z2)]
    assert not dominant_values(Ap, cls, n, M), "A' dominant"
    tasks = []; primes = {}
    for a in Ap:
        k = cls[a]
        if k[0] == "1":
            primes[k[1]] = primes.get(k[1], 0) + 1
            if k[2] >= 2: tasks.append(k[2])
        elif k[0] == "2":
            for v in k[1]:
                if v >= 2: tasks.append(v)
        else:
            tasks.append(k[1]); tasks.append(k[2])
    jobs = [v for v in tasks if v * n > M or is_medium(v, n, M)]  # class-3 moduli (>Y) and medium
    small = [v for v in tasks if 2 * n * v <= M]
    assert len(jobs) + len(small) == len(tasks)
    adj = [[t for t in mults(v, X, M) if t not in F] for v in jobs]
    mj = kuhn(jobs, adj)
    if any(t is None for t in mj):
        return {"ok": False, "why": "matching", "A": A, "X": X, "anchors": anc,
                "unmatched": [jobs[j] for j in range(len(jobs)) if mj[j] is None]}
    used = set(F)
    for j, t in enumerate(mj):
        put(t, jobs[j]); used.add(t)
    for v in small:
        t = next((t for t in mults(v, X, M) if t not in used), None)
        assert t is not None, "small task"
        put(t, v); used.add(t)
    for p, mu in primes.items():
        cnt = 0
        for t in mults(p, X, M):
            if cnt == mu: break
            if prod(placed.get(t, [1])) % p != 0:
                put(t, p); cnt += 1
        assert cnt == mu, "class-1 prime"
    # verification
    for t, fs in placed.items():
        assert t % prod(fs) == 0, ("position", t, fs)
    allf = prod(f for fs in placed.values() for f in fs)
    PA = prod(A)
    assert allf == PA, "factor product != prod A"
    B = list(placed)
    assert prod(B) % PA == 0
    nb = len(B)
    ok = nb <= 2 * n - 2
    res = {"ok": ok, "nb": nb, "n": n, "M": M, "tag": tag, "kind": anc[0],
           "classes": tuple(sum(1 for a in Ap if cls[a][0] == c) for c in "123"),
           "njobs": len(jobs)}
    if check_slack:
        # extra diagnostics: Hall surplus with F removed -> try forbidding 1 more random position used by a job
        pass
    if not ok: res.update({"A": A, "X": X, "why": "count"})
    return res
