"""Hu-decomposition cover (note quadratic-b-claude-2026-12-04.md), exact integers.

classify(A, n, M)        -> per-element class data (r = n, Y = M/n), with all the
                            structural claims of Section 2 asserted.
cover(A, n, M, X, ...)   -> builds B in the window I = [X+1, X+M] exactly as in the
                            proof of Theorem A (class-3 + medium jobs by bipartite
                            matching, a*-trick, small tasks greedy, class-1 primes by
                            valuation dominance), checks prod(A) | prod(B) and |B| <= 2n.
c3_margins(...)          -> exact max over d of m_d/N_d + E_d for the class-3 family.
Pure Python, exact integer / Fraction arithmetic.
"""
from fractions import Fraction as F
from math import gcd, isqrt
import random

def spf(x):
    if x % 2 == 0:
        return 2
    i = 3
    while i * i <= x:
        if x % i == 0:
            return i
        i += 2
    return x

def isprime(x):
    return x > 1 and spf(x) == x

def factor(x):
    fs = {}
    while x > 1:
        p = spf(x)
        fs[p] = fs.get(p, 0) + 1
        x //= p
    return fs

def divisors(x):
    ds = [1]
    for p, e in factor(x).items():
        ds = [d * p ** k for d in ds for k in range(e + 1)]
    return sorted(ds)

def pairs_le(a, Y_num, Y_den):
    """all (u,v), u<=v, u*v=a, u,v <= Y (Y = Y_num/Y_den)."""
    out = []
    for u in divisors(a):
        v = a // u
        if u <= v and v * Y_den <= Y_num:
            out.append((u, v))
    return out

def classify(A, n, M, pair_rule='balanced', rng=None):
    """Return list of dicts. Y = M/n (exact rational, compared as M/n)."""
    assert M >= 1
    out = []
    for a in A:
        rec = {'a': a}
        # class 1: prime p > Y  <=> p*n > M
        big = [p for p in factor(a) if p * n > M]
        if big:
            assert len(big) == 1
            p = big[0]
            if M >= n * n:
                assert a % (p * p) != 0
            c = a // p
            if M >= n * n:
                assert c * p == a and c < n, (a, p, c)
            rec.update(cls=1, p=p, c=c)
            out.append(rec)
            continue
        prs = pairs_le(a, M, n)
        if prs:
            if pair_rule == 'balanced':
                u, v = prs[-1]          # largest u => smallest max factor
            elif pair_rule == 'random':
                u, v = rng.choice(prs)
            else:
                u, v = prs[0]           # (1,a) if allowed, else most unbalanced
            rec.update(cls=2, u=u, v=v)
            out.append(rec)
            continue
        # class 3: least divisor > r = n
        d = min(x for x in divisors(a) if x > n)
        p = spf(d)
        u = d // p
        c = a // d
        rec.update(cls=3, d=d, p=p, u=u, c=c)
        if M >= n * n:
            assert all(q <= n for q in factor(a)), a
            assert d * n > M, (a, d)               # d > Y
            assert p != d, (a, d)                  # composite
            assert p <= u and u <= n and u <= c < n, (a, d, u, c)
            assert d ** 3 <= M * M                 # d <= M^{2/3}
        out.append(rec)
    if M >= n * n:
        ds = {}
        for r in out:
            if r['cls'] == 3:
                ds.setdefault(r['d'], []).append(r)
        for d, rs in ds.items():
            q = M // d
            u = rs[0]['u']
            assert len(rs) <= q - u + 1, (d, len(rs), q, u)
        keys = list(ds)
        for i in range(len(keys)):
            for j in range(i + 1, len(keys)):
                d, e = keys[i], keys[j]
                assert d % e and e % d
                g = gcd(d, e)
                ud, ue = ds[d][0]['u'], ds[e][0]['u']
                assert g <= min(ud, ue)
                # refined gamma: 2g^2 <= M, and g = d/2 needs 3g^2 <= M
                for (x, ux) in ((d, ud), (e, ue)):
                    if 2 * g == x:
                        assert 3 * g * g <= M, (d, e, g)
                    else:
                        assert 2 * g * g <= M, (d, e, g)
    return out

def mults(m, X, M):
    """multiples of m in [X+1, X+M]."""
    first = ((X // m) + 1) * m
    return list(range(first, X + M + 1, m))

def bipartite_match(jobs, adj):
    """jobs: list of job ids; adj[j] = list of positions. Kuhn's algorithm.
    returns dict job->pos or None if not all matched (plus deficiency)."""
    match_pos = {}
    match_job = {}
    import sys
    sys.setrecursionlimit(100000)
    def try_job(j, seen):
        for t in adj[j]:
            if t in seen:
                continue
            seen.add(t)
            if t not in match_pos or try_job(match_pos[t], seen):
                match_pos[t] = j
                match_job[j] = t
                return True
        return False
    unmatched = 0
    for j in jobs:
        if not try_job(j, set()):
            unmatched += 1
    return match_job, unmatched

def c3_margins(recs, n, M, X, deleted=()):
    """exact max_d (m_d/N_d + E_d) over the whole class-3 family in window."""
    ds = {}
    for r in recs:
        if r['cls'] == 3:
            ds[r['d']] = ds.get(r['d'], 0) + 1
    if not ds:
        return None
    S = {d: set(mults(d, X, M)) - set(deleted) for d in ds}
    worst = F(0)
    for d, md in ds.items():
        Nd = len(S[d])
        E = F(0)
        for e, me in ds.items():
            if e == d:
                continue
            Nde = len(S[d] & S[e])
            if Nde:
                E += F(me * Nde, Nd * len(S[e]))
        val = F(md, Nd) + E
        if val > worst:
            worst = val
    return worst

def cover(A, n, M, X, pair_rule='balanced', rng=None, use_astar=True):
    """Build B per the proof. Returns dict with B, ok flags, diagnostics."""
    recs = classify(A, n, M, pair_rule, rng)
    two_n_den = 2 * n          # small iff v <= M/(2n)  <=> 2n*v <= M
    jobs = []                  # (kind, value, owner index)
    astar = None
    n1 = sum(1 for r in recs if r['cls'] == 1)
    m = sum(1 for r in recs if r['cls'] == 2)
    n3 = sum(1 for r in recs if r['cls'] == 3)
    # medium values: M/(2n) < v <= Y
    def medium(v):
        return v > 1 and 2 * n * v > M and v * n <= M
    # dominant square detection
    if use_astar and m >= 1:
        for r in recs:
            if r['cls'] == 2 and r['u'] == r['v'] and medium(r['v']):
                v = r['v']
                if all(x['cls'] != 2 or v in (x['u'], x['v']) for x in recs):
                    astar = r
                break
    tstar = None
    if astar is not None:
        v2 = astar['v'] ** 2
        tstar = mults(v2, X, M)[0]
    tasks_med, tasks_small = [], []
    for i, r in enumerate(recs):
        if r is astar:
            continue
        if r['cls'] == 1:
            vals = [r['c']]
        elif r['cls'] == 2:
            vals = [r['u'], r['v']]
        else:
            jobs.append(('d', r['d'], i))
            vals = [r['c']]
        for v in vals:
            if v == 1:
                continue
            (tasks_med if medium(v) else tasks_small).append(('t', v, i))
    jobs += tasks_med
    adj = {}
    for k, j in enumerate(jobs):
        ps = mults(j[1], X, M)
        if tstar is not None:
            ps = [t for t in ps if t != tstar]
        adj[k] = ps
    match, unmatched = bipartite_match(list(range(len(jobs))), adj)
    res = {'n1': n1, 'm': m, 'n3': n3, 'astar': astar is not None,
           'jobs': len(jobs), 'unmatched': unmatched, 'ok': False}
    if unmatched:
        return res
    used = {}
    for k, t in match.items():
        used[t] = jobs[k][1]
    if tstar is not None:
        used[tstar] = astar['a']
    # small tasks greedy
    for j in tasks_small:
        for t in mults(j[1], X, M):
            if t not in used:
                used[t] = j[1]
                break
        else:
            res['small_fail'] = True
            return res
    # class-1 primes: valuation dominance
    primes = {}
    for r in recs:
        if r['cls'] == 1:
            primes[r['p']] = primes.get(r['p'], 0) + 1
    extra = {}
    for p, mu in primes.items():
        ms = mults(p, X, M)
        assert len(ms) >= mu
        chosen = [t for t in ms if t in used or t in extra][:mu]
        for t in ms:
            if len(chosen) >= mu:
                break
            if t not in chosen:
                chosen.append(t)
        for t in chosen:
            extra.setdefault(t, []).append(p)
    B = set(used) | set(extra)
    # verify: product of assigned factors divides each position; prod A | prod B
    for t in B:
        f = used.get(t, 1)
        for p in extra.get(t, []):
            f *= p
        assert t % f == 0, (t, f)
    PA = 1
    for a in A:
        PA *= a
    PB = 1
    for t in B:
        PB *= t
    assert PB % PA == 0
    res.update(ok=len(B) <= 2 * n, size=len(B))
    return res
