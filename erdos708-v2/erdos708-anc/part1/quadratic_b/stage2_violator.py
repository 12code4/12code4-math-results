"""Reproduce a Stage-2 job-Hall failure (run_stage2.py, square-jobs mode) and extract a
Hall violator by Koenig: jobs reachable from an unmatched job by alternating paths.
Usage: python3 stage2_violator.py SEED NLIST CLIST TRIALS   (same arguments as run_stage2 ... allsq)
Prints, for the first failure: A, window, the violating job set (values, multiplicities),
its neighbourhood size, and the elements of A that own those jobs."""
import sys, random
from math import gcd
from fractions import Fraction as F
from collections import Counter
sys.path.insert(0, __file__.rsplit('/', 1)[0])
import run_stage2 as rs
from qb2 import classify2
from qb import mults, bipartite_match

def jobs_of(A, n, M):
    recs = classify2(A, n, M)
    med = lambda v: v > 1 and 2 * n * v > M
    jobs = []
    for r in recs:
        if r['cls'] == 2 and r['u'] == r['v'] and med(r['v']):
            jobs.append(('sq', r['v'] ** 2, r['a'])); continue
        vals = [r['c']] if r['cls'] in (1, 3) else [r['u'], r['v']]
        if r['cls'] == 3: jobs.append(('d', r['d'], r['a']))
        for v in vals:
            if med(v): jobs.append(('t', v, r['a']))
    return jobs

def violator(jobs, X, M):
    adj = {k: mults(j[1], X, M) for k, j in enumerate(jobs)}
    match, un = bipartite_match(list(range(len(jobs))), adj)
    if not un: return None
    pos2job = {t: k for k, t in match.items()}
    free = [k for k in adj if k not in match]
    S = {free[0]}; stack = [free[0]]; N = set()
    while stack:
        k = stack.pop()
        for t in adj[k]:
            if t in N: continue
            N.add(t)
            j2 = pos2job.get(t)
            if j2 is not None and j2 not in S:
                S.add(j2); stack.append(j2)
    return S, N

if __name__ == '__main__':
    rng = random.Random(int(sys.argv[1]))
    ns = [int(x) for x in sys.argv[2].split(',')]; cs = [F(x) for x in sys.argv[3].split(',')]; T = int(sys.argv[4])
    for n in ns:
        for c in cs:
            M = int(c * n * n)
            for kind in ('random', 'top', 'focus', 'focus_hi', 'class3'):
                for _ in range(T):
                    A = rs.gen(kind, n, M, rng)
                    if len(A) != n: continue
                    recs = classify2(A, n, M)
                    mods = sorted({r['d'] for r in recs if r['cls'] == 3} |
                                  {x for r in recs if r['cls'] == 2 for x in (r['u'], r['v']) if 2 * n * x > M})
                    Xs = [rng.randint(0, 10 ** 12)]
                    for _ in range(4):
                        sub = rng.sample(mods, min(len(mods), rng.randint(1, 3))) if mods else [1]
                        P = 1
                        for x in sub: P = P * x // gcd(P, x)
                        for off in (M // 2, rng.randint(0, M - 1), 0):
                            if P - 1 - off >= 0: Xs.append(P - 1 - off)
                    for X in Xs:
                        jobs = jobs_of(A, n, M)
                        r = violator(jobs, X, M)
                        if r:
                            S, N = r
                            vals = Counter((jobs[k][0], jobs[k][1]) for k in S)
                            owners = sorted({jobs[k][2] for k in S})
                            print('n', n, 'M', M, 'X', X, 'kind', kind)
                            print('violator: |S| =', len(S), ' |N(S)| =', len(N))
                            print('values:', sorted(vals.items()))
                            print('owners (%d):' % len(owners), owners)
                            print('A:', A)
                            print('classes:', Counter(x['cls'] for x in recs))
                            sys.exit(0)
