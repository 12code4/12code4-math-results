"""Referee: independent implementation of the Theorem QB construction (classes, a*-trick, job matching,
small tasks, class-1 primes) and an exact check that the produced B has |B| <= 2n and prod A | prod B.
Own code. Usage: python3 ref_cover.py seed n_list c_list trials"""
import sys, random
from math import isqrt, gcd
from fractions import Fraction as Fr
from collections import Counter

import os
PAIRMODE = os.environ.get('PAIRMODE', 'rand')
N_SPF = 3_000_000
spf = list(range(N_SPF+1))
for i in range(2, isqrt(N_SPF)+1):
    if spf[i] == i:
        for j in range(i*i, N_SPF+1, i):
            if spf[j] == j: spf[j] = i
def fac(m):
    c = Counter()
    while m > 1: q = spf[m]; c[q] += 1; m //= q
    return c
def divisors(m):
    ds = [1]
    for q, e in fac(m).items(): ds = [x*q**k for x in ds for k in range(e+1)]
    return sorted(ds)

def classify(A, n, M, rng):
    Y = Fr(M, n); out = []
    for a in A:
        P = max(fac(a))
        if P > Y: out.append((1, P, a//P)); continue
        pairs = [(u, a//u) for u in divisors(a) if u*u <= a and a//u <= Y]
        if pairs: out.append((2,) + (max(pairs, key=lambda p: p[1]) if PAIRMODE == 'maxv' else rng.choice(pairs))); continue
        d = next(x for x in divisors(a) if x > n); out.append((3, d, a//d))
    return out

def matching(jobs, nbrs):
    match_pos = {}
    def aug(j, seen):
        for t in nbrs[j]:
            if t in seen: continue
            seen.add(t)
            if t not in match_pos or aug(match_pos[t], seen):
                match_pos[t] = j; return True
        return False
    sys.setrecursionlimit(100000)
    for j in range(len(jobs)):
        if not aug(j, set()): return None
    return {j: t for t, j in match_pos.items()}

def cover(A, n, X, rng):
    M = max(A); Y = Fr(M, n); lo, hi = X+1, X+M
    cls = classify(A, n, M, rng)
    mults = lambda m: list(range(((lo + m - 1)//m)*m, hi+1, m))
    c2 = [c for c in cls if c[0] == 2]
    # dominant square
    astar = None
    for c in c2:
        v = c[2]
        if c[1] == v and Y/2 < v <= Y and all(v in (e[1], e[2]) for e in c2): astar = v
    tstar = mults(astar*astar)[0] if astar else None
    tasks = []; primes = Counter(); used_astar = False
    for c in cls:
        if c[0] == 1:
            primes[c[1]] += 1
            if c[2] >= 2: tasks.append(c[2])
        elif c[0] == 2:
            if astar and not used_astar and c[1] == c[2] == astar: used_astar = True; continue
            tasks += [x for x in c[1:] if x >= 2]
        else: tasks += [c[1], c[2]]
    jobs = [v for v in tasks if v > Y/2]; small = [v for v in tasks if v <= Y/2]
    nbrs = [[t for t in mults(v) if t != tstar] for v in jobs]
    mt = matching(jobs, nbrs)
    if mt is None: return 'MATCHFAIL', cls, astar
    place = {}
    if tstar: place[tstar] = [astar*astar]
    for j, t in mt.items(): place[t] = [jobs[j]]
    for v in small:
        t = next((t for t in mults(v) if t not in place), None)
        if t is None: return 'SMALLFAIL', cls, astar
        place[t] = [v]
    for p, mu in primes.items():
        ms = mults(p); ms.sort(key=lambda t: t not in place)
        if len(ms) < mu: return 'PRIMEFAIL', cls, astar
        for t in ms[:mu]: place.setdefault(t, []).append(p)
    # verify
    for t, fs in place.items():
        prod = 1
        for f in fs: prod *= f
        if t % prod: return 'BADPOS', cls, astar
    need = Counter(); have = Counter()
    for a in A: need.update(fac(a))
    for q in need:
        for t in place:
            x = t
            while x % q == 0: have[q] += 1; x //= q
    if any(have[q] < e for q, e in need.items()): return 'NOTDIV', cls, astar
    if len(place) > 2*n: return 'TOOMANY %d' % len(place), cls, astar
    return 'ok', len(place), astar

def gen(fam, n, M, rng):
    Y = Fr(M, n)
    if fam == 'random': pool = range(2, M)
    elif fam == 'top': pool = range(max(2, M - 4*n), M)
    elif fam == 'class3':
        pool = [a for a in range(n+1, M) if max(fac(a)) <= n and not any(u*u <= a and a//u <= Y for u in divisors(a))]
    elif fam == 'medium':
        lo_ = int(Y/2)+1; hi_ = int(Y)
        pool = sorted({u*v for u in range(lo_, hi_+1) for v in range(1, hi_+1) if u*v < M})
    elif fam == 'domsq':
        v = rng.randint(int(Y/2)+1, max(int(Y/2)+1, isqrt(M-1))) ; pool = [v*k for k in range(1, M//v) if v*k < M] or list(range(2, M))
        A = set(rng.sample(pool, min(n-2, len(pool)))) | ({v*v} if v*v < M else set())
        A.discard(M)
        while len(A) < n-1: A.add(rng.randrange(2, M))
        return sorted(list(A)[:n-1]) + [M]
    elif fam == 'mixed':
        pool3 = [a for a in range(n+1, M) if max(fac(a)) <= n and not any(u*u <= a and a//u <= Y for u in divisors(a))]
        poolm = [u*v for u in range(int(Y/2)+1, int(Y)+1) for v in range(int(Y/2)+1, int(Y)+1) if u <= v and u*v < M]
        pool = list(set(pool3) | set(poolm))
    pool = [a for a in pool if a != M]
    if len(pool) < n-1: pool = list(range(2, M))
    return sorted(rng.sample(pool, n-1)) + [M]

def window(A, M, rng):
    if rng.random() < 0.5: return rng.randrange(0, 10**6)
    # align: X+1 just at/after a multiple of lcm of a few elements' big parts
    L = 1
    for a in rng.sample(A, min(3, len(A))):
        L = L*a//gcd(L, a)
        if L > 10**12: break
    k = rng.randrange(1, 4)
    return max(0, k*L - rng.randrange(0, M))

if __name__ == '__main__':
    seed = int(sys.argv[1]); ns = [int(x) for x in sys.argv[2].split(',')]
    cs = [Fr(x) for x in sys.argv[3].split(',')]; trials = int(sys.argv[4])
    rng = random.Random(seed); tot = Counter(); bad = []
    for n in ns:
        for c in cs:
            M = max(int(c*n*n), n*n) if c >= 1 else int(c*n*n)
            for fam in ('random', 'top', 'class3', 'medium', 'domsq', 'mixed'):
                for _ in range(trials):
                    A = gen(fam, n, M, rng)
                    if len(set(A)) != n: continue
                    X = window(A, M, rng)
                    r = cover(A, n, X, rng)
                    tot[r[0].split()[0]] += 1; tot['astar'] += bool(r[2])
                    if r[0] != 'ok': bad.append((n, M, fam, X, r[0], A))
    print(dict(tot))
    for b in bad[:10]: print(b)
