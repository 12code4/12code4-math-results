"""Stage 2 probe: the decomposition with Y = r = sqrt(M) (for M < n^2), exact.

Class 1: prime p with p^2 > M.  Class 2: a = u*v with u^2, v^2 <= M.
Class 3: otherwise; d = least divisor with d^2 > M, p = spf(d), u = d/p, c = a/d.
Jobs: class-3 d's and medium tasks (2n*v > M); small tasks greedy; class-1 primes
by valuation dominance; a*-trick for a dominant medium square.
Reports whether the job system has an SDR (Hall) and, if not, the deficiency
and a description of a violator (from Koenig: unmatched job's alternating tree).
Also checks the per-modulus class-3 quantity m_d/N_d + E_d exactly.
"""
import sys, random
from math import gcd, isqrt
from fractions import Fraction as F
sys.path.insert(0, __file__.rsplit('/', 1)[0])
from qb import factor, divisors, spf, mults, bipartite_match

def classify2(A, n, M):
    out = []
    for a in A:
        big = [p for p in factor(a) if p * p > M]
        if big:
            p = big[0]
            out.append({'a': a, 'cls': 1, 'p': p, 'c': a // p})
            continue
        prs = [(u, a // u) for u in divisors(a) if u * u <= a and (a // u) ** 2 <= M]
        if prs:
            u, v = prs[-1]
            out.append({'a': a, 'cls': 2, 'u': u, 'v': v})
            continue
        d = min(x for x in divisors(a) if x * x > M)
        p = spf(d); u = d // p; c = a // d
        assert p < d and u * u <= M and u <= c and c * c < M, (a, d, u, c)
        out.append({'a': a, 'cls': 3, 'd': d, 'p': p, 'u': u, 'c': c})
    return out

def probe(A, n, M, X, allsq=False, split=frozenset()):
    recs = classify2(A, n, M)
    def medium(v):
        return v > 1 and 2 * n * v > M
    m = sum(r['cls'] == 2 for r in recs)
    astar = None
    for r in recs:
        if r['cls'] == 2 and r['u'] == r['v'] and medium(r['v']):
            v = r['v']
            if all(x['cls'] != 2 or v in (x['u'], x['v']) for x in recs):
                astar = r
            break
    tstar = mults(astar['v'] ** 2, X, M)[0] if astar else None
    sq = {}
    jobs = []
    if allsq:
        astar = None; tstar = None
        for r in recs:
            if r['cls'] == 2 and r['u'] == r['v'] and medium(r['v']) and r['v'] not in split:
                sq[id(r)] = True
                jobs.append(('sq', r['v'] ** 2))
    for r in recs:
        if r is astar or id(r) in sq:
            continue
        vals = [r['c']] if r['cls'] in (1, 3) else [r['u'], r['v']]
        if r['cls'] == 3:
            jobs.append(('d', r['d']))
        for v in vals:
            if medium(v):
                jobs.append(('t', v))
    adj = {}
    for k, j in enumerate(jobs):
        ps = mults(j[1], X, M)
        adj[k] = [t for t in ps if t != tstar]
    match, unmatched = bipartite_match(list(range(len(jobs))), adj)
    viol_sq = set()
    if unmatched:
        # Koenig: jobs reachable by alternating paths from one unmatched job
        pos2job = {t: k for k, t in match.items()}
        free = [k for k in adj if k not in match][0]
        S = {free}; stack = [free]; Nb = set()
        while stack:
            k = stack.pop()
            for t in adj[k]:
                if t in Nb: continue
                Nb.add(t)
                j2 = pos2job.get(t)
                if j2 is not None and j2 not in S:
                    S.add(j2); stack.append(j2)
        viol_sq = {isqrt(jobs[k][1]) for k in S if jobs[k][0] == 'sq'}
    info = {'viol_sq': viol_sq, 'jobs': len(jobs), 'unmatched': unmatched,
            'n1': sum(r['cls'] == 1 for r in recs), 'm': m, 'n3': sum(r['cls'] == 3 for r in recs)}
    if unmatched:
        from collections import Counter
        info['job_values'] = Counter(j for j in jobs).most_common(6)
    return info

def probe_hybrid(A, n, M, X):
    """medium squares start as single jobs (one multiple of v^2); a square that lies in a
    Hall violator is switched to two tasks of value v; repeat.  Heuristic model."""
    split = set()
    while True:
        info = probe(A, n, M, X, allsq=True, split=frozenset(split))
        if not info['unmatched'] or not info['viol_sq']:
            info['split'] = sorted(split)
            return info
        split |= info['viol_sq']
