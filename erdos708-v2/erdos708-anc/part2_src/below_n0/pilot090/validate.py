# hall20 cross-checks (not part of the certificate):
#  gs   : G+ (ref.gplus) contains GS(M; 2n-2) (lab gscore.gs_list), on sampled (n, M) of the work list
#  match: exact Kuhn matching (lab thm3/real2k.kuhn) of all hard-piece instances of n-sets A subset GS(M; 2n-2)
#         with max A = M, random and adversarial A, random and aligned windows, at certified (n, M)
# usage: validate.py gs worklist stride | validate.py match worklist stride sets_per_point seed
import os, sys, random
from math import gcd
sys.dont_write_bytecode = True
ROOT = os.environ.get('ERDOS708', '/path/to/erdos-708')
sys.path.insert(0, ROOT + '/src/hall_dec3'); sys.path.insert(0, ROOT + '/src/hall_dec3/thm3')
import gscore
from real2k import kuhn, mult
import ref

def lcm(a, b): return a // gcd(a, b) * b

def pts(fn, stride):
    for k, line in enumerate(open(fn)):
        if k % stride == 0:
            n, M, mask = map(int, line.split()[:3]); yield n, M, mask

def gs_check(fn, stride):
    bad = 0; tot = 0; extra = 0
    for n, M, mask in pts(fn, stride):
        GS = set(gscore.gs_list(M, 2 * n - 2)); Gp = set(d for d, f in ref.gplus(n, M))
        ok = GS <= Gp; bad += (not ok); tot += 1; extra += len(Gp) - len(GS)
        print('gs\t%d\t%d\t|GS|=%d\t|G+|=%d\tsubset=%s\tM_in_GS=%s' % (n, M, len(GS), len(Gp), ok, M in GS), flush=True)
    print('gs summary: points=%d not-subset=%d' % (tot, bad))

def hp(n, M, a, ps):
    b = min(d for d in gscore.divisors(gscore.factor(a, ps)) if 2 * n * d > M)
    c = a // b
    return [x for x in (b, c) if 2 * n * x > M]

def match_check(fn, stride, per, seed):
    rnd = random.Random(seed); tests = 0; fails = 0
    for n, M, mask in pts(fn, stride):
        r = 2 * n - 2; ps = gscore.primes_upto(r); G = gscore.gs_list(M, r)
        assert G and G[-1] == M
        H = {a: hp(n, M, a, ps) for a in G}
        others = [a for a in G if a != M]
        if len(others) < n - 1: continue
        vals = sorted(set(x for h in H.values() for x in h))
        weak = [v for v in vals if v < 2 * n and M // v < n + 3]
        fam = []
        for _ in range(per): fam.append(rnd.sample(others, n - 1))
        # adversarial: elements whose hard pieces are all weak small values / largest values / biggest beta classes
        key1 = sorted(others, key=lambda a: min(H[a]) if H[a] else 0, reverse=True)
        fam.append(key1[:n - 1])
        two = [a for a in others if len(H[a]) == 2]
        fam.append(sorted(two, key=lambda a: -min(H[a]))[:n - 1] + key1[:max(0, n - 1 - len(two))])
        if weak:
            v = rnd.choice(weak); onv = [a for a in others if v in H[a]]
            fam.append((onv + key1)[:n - 1])
        bigs = [a for a in others if H[a] and H[a][0] >= 2 * n]
        fam.append((sorted(bigs, key=lambda a: -H[a][0]) + key1)[:n - 1])
        for A in fam:
            A = list(dict.fromkeys(A))[:n - 1] + [M]
            inst = [x for a in A for x in H[a]]
            if not inst: continue
            wins = [rnd.randrange(0, 10 ** 9), 0]
            for _ in range(2):
                p, q = rnd.sample(sorted(set(inst)), 2) if len(set(inst)) > 1 else (inst[0], inst[0])
                wins.append(lcm(p, q) * rnd.randrange(1, 1000))
            for X in wins:
                adj = [mult(p, X, M) for p in inst]
                m = kuhn(adj); tests += 1
                if m < len(inst):
                    fails += 1; print('FAIL', n, M, X, len(inst), m, flush=True)
        print('match\t%d\t%d\tsets=%d\ttests_so_far=%d\tfails=%d' % (n, M, len(fam), tests, fails), flush=True)
    print('match summary: tests=%d fails=%d' % (tests, fails))

if __name__ == '__main__':
    if sys.argv[1] == 'gs': gs_check(sys.argv[2], int(sys.argv[3]))
    else: match_check(sys.argv[2], int(sys.argv[3]), int(sys.argv[4]), int(sys.argv[5]))
