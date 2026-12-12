"""Stage 2 probe driver: M = c n^2 with c < 1; adversarial families aimed at a single
medium value v (class-2 elements v*x, class-3 elements with v | d, class-1/3 cofactors
equal to v), plus random/top/class-3 families.  Reports Hall failures of the job system.
Usage: python3 run_stage2.py SEED NLIST CLIST TRIALS [plain|allsq|hybrid]
"""
import sys, random
from math import isqrt, gcd
from fractions import Fraction as F
sys.path.insert(0, __file__.rsplit('/', 1)[0])
from qb2 import classify2, probe, probe_hybrid
from qb import isprime

def gen(kind, n, M, rng):
    S = {M}
    R = isqrt(M)
    def add(cands):
        cands = [c for c in dict.fromkeys(cands) if 2 <= c <= M]
        rng.shuffle(cands)
        for c in cands:
            if len(S) >= n: break
            S.add(c)
    if kind == 'random':
        pass
    elif kind == 'top':
        add(range(M - 3 * n, M + 1))
    elif kind.startswith('focus'):
        # medium v; everything that puts a job into C_v
        lo = M // (2 * n) + 1
        vs = [v for v in range(lo, R + 1)]
        if not vs: vs = [R]
        if kind == 'focus_hi':
            v = rng.choice(vs[len(vs) // 2:])
        else:
            v = rng.choice(vs)
        cand = []
        cand += [v * x for x in range(1, M // v + 1)]          # class 2 / 3 with factor v
        cand += [v * j * c for j in range(2, M // v + 1) for c in range(v, M // (v * j) + 1)]
        add(cand)
    elif kind == 'class3':
        c3 = []
        for a in range(max(2, M // 2), M + 1):
            if classify2([a], n, M)[0]['cls'] == 3: c3.append(a)
        add(c3)
    while len(S) < n:
        S.add(rng.randint(2, M))
    A = sorted(S)[-n:]
    if M not in A: A[0] = M
    return sorted(set(A))

if __name__ == '__main__':
    rng = random.Random(int(sys.argv[1]))
    ns = [int(x) for x in sys.argv[2].split(',')]
    cs = [F(x) for x in sys.argv[3].split(',')]
    T = int(sys.argv[4])
    MODE = sys.argv[5] if len(sys.argv) > 5 else 'plain'   # plain | allsq | hybrid
    ALLSQ = MODE == 'allsq'
    tot = 0; fails = []
    for n in ns:
        for c in cs:
            M = int(c * n * n)
            for kind in ('random', 'top', 'focus', 'focus_hi', 'class3'):
                for _ in range(T):
                    A = gen(kind, n, M, rng)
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
                        tot += 1
                        info = probe_hybrid(A, n, M, X) if MODE == 'hybrid' else probe(A, n, M, X, allsq=ALLSQ)
                        if info['unmatched']:
                            fails.append((kind, n, M, X, info))
    for f in fails[:15]:
        print('HALLFAIL', f)
    print('SUMMARY stage2 tests', tot, 'job-Hall failures', len(fails))
