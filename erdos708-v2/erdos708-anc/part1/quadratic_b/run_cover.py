"""Random + adversarial tests of Theorem A's construction (M >= n^2) and of the
class-3 margin.  Usage: python3 run_cover.py SEED NLIST CLIST TRIALS [noastar] [KINDS]
(noastar: build the cover without the a*-trick; KINDS: comma list of families)
Writes one line per (family, n, M, window) summary to stdout; final summary line.
"""
import sys, random
from math import isqrt, gcd
from fractions import Fraction as F
sys.path.insert(0, __file__.rsplit('/', 1)[0])
from qb import classify, cover, c3_margins, mults, spf, isprime, divisors

def class3_pool(n, M, lo):
    """all class-3 numbers in [lo, M] (r=n, Y=M/n) -- by brute force."""
    out = []
    for a in range(max(lo, 2), M + 1):
        r = classify([a], n, M)[0]
        if r['cls'] == 3:
            out.append(a)
    return out

def gen(kind, n, M, rng, pools):
    S = {M}
    def add_until(cands):
        cands = [c for c in set(cands) if 2 <= c <= M]
        rng.shuffle(cands)
        for c in cands:
            if len(S) >= n:
                break
            S.add(c)
    Y = M // n
    if kind == 'random':
        while len(S) < n:
            S.add(rng.randint(2, M))
    elif kind == 'top':
        add_until(range(M - 3 * n, M + 1))
    elif kind == 'class3':
        add_until(pools.setdefault((n, M, 'c3'), class3_pool(n, M, M // 3)))
    elif kind == 'class3all':
        add_until(pools.setdefault((n, M, 'c3all'), class3_pool(n, M, 2)))
    elif kind == 'nearsqrt':
        r = isqrt(M)
        ps = [p for p in range(max(2, r // 2), 2 * r + 2) if isprime(p)]
        add_until([p * q for p in ps for q in ps if p * q <= M])
    elif kind == 'multd':
        d = rng.choice([x for x in range(Y + 1, max(Y + 2, int(M ** (2 / 3)))) if not isprime(x)] or [Y + 1])
        add_until([d * c for c in range(1, M // d + 1)])
        add_until(pools.setdefault((n, M, 'c3'), class3_pool(n, M, M // 3)))
    elif kind == 'medium':
        lo = Y // 2 + 1
        vs = list(range(lo, Y + 1))
        add_until([x * y for x in vs for y in vs if x * y <= M])
        add_until([x * c for x in vs for c in range(1, n)])
    elif kind == 'domsq':
        # dominant square: all class-2 elements contain a medium v, v^2 in A
        cands = [v for v in range(Y // 2 + 1, Y + 1) if v * v <= M]
        if not cands:
            cands = [isqrt(M)]
        v = rng.choice(cands)
        S.add(v * v)
        add_until([v * x for x in range(1, min(Y, M // v) + 1)])
        add_until(pools.setdefault((n, M, 'c3'), class3_pool(n, M, M // 3)))
    elif kind == 'smallprimes':
        # products of many small primes (class 3 with p=2,3)
        add_until([a for a in range(M // 2, M + 1) if max(divisors(a)[1:2] or [a]) <= 3 and a % 6 == 0])
        add_until(pools.setdefault((n, M, 'c3'), class3_pool(n, M, M // 3)))
    while len(S) < n:
        S.add(rng.randint(2, M))
    A = sorted(S)
    if len(A) > n:
        A = A[-n:]
        if M not in A:
            A[0] = M
    return sorted(set(A))

def windows(A, n, M, rng):
    recs = classify(A, n, M)
    mods = sorted({r['d'] for r in recs if r['cls'] == 3} |
                  {v for r in recs if r['cls'] == 2 for v in (r['u'], r['v']) if 2 * n * v > M})
    Xs = [rng.randint(0, 10 ** 12)]
    for _ in range(4):
        sub = rng.sample(mods, min(len(mods), rng.randint(1, 4))) if mods else [1]
        P = 1
        for x in sub:
            P = P * x // gcd(P, x)
        k = rng.randint(1, 3)
        for off in (M // 2, rng.randint(0, M - 1)):
            X = k * P - 1 - off
            if X >= 0:
                Xs.append(X)
    return Xs

if __name__ == '__main__':
    seed = int(sys.argv[1]); rng = random.Random(seed)
    ns = [int(x) for x in sys.argv[2].split(',')]
    cs = [F(x) for x in sys.argv[3].split(',')]
    trials = int(sys.argv[4])
    kinds = ['random', 'top', 'class3', 'class3all', 'nearsqrt', 'multd', 'medium', 'domsq', 'smallprimes']
    use_astar = not (len(sys.argv) > 5 and sys.argv[5] == 'noastar')
    if len(sys.argv) > 6:
        kinds = sys.argv[6].split(',')
    pools = {}
    tot = fails = 0
    worst_c3 = F(0); worst_where = None
    maxsize = 0
    nastar = 0
    for n in ns:
        for c in cs:
            M = int(c * n * n)
            for kind in kinds:
                for t in range(trials):
                    A = gen(kind, n, M, rng, pools)
                    if len(A) != n or max(A) != M:
                        continue
                    for X in windows(A, n, M, rng):
                        tot += 1
                        res = cover(A, n, M, X, pair_rule=rng.choice(['balanced', 'random', 'first']), rng=rng, use_astar=use_astar)
                        nastar += res.get('astar', False)
                        if not res['ok']:
                            fails += 1
                            print('FAIL', kind, n, M, X, res, A)
                        else:
                            maxsize = max(maxsize, res['size'] - 2 * n)
                        recs = classify(A, n, M)
                        w = c3_margins(recs, n, M, X)
                        if w is not None and w > worst_c3:
                            worst_c3 = w; worst_where = (kind, n, M, X)
    print('SUMMARY tests', tot, 'fails', fails, 'max(|B|-2n)', maxsize, 'astar-used', nastar,
          'max_d (m_d/N_d+E_d)', float(worst_c3), worst_where)
