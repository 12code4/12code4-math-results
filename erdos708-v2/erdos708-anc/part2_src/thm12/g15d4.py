# hall15: real-data guards for Theorem 12(b): Lemma K5 (5-antichains) and Prop D4 steps (4-antichain V_min vs big
# classes).  Exact integers/Fractions.  usage: g15d4.py n1,n2,.. nM CLO CHI
import sys, random, math, itertools
from fractions import Fraction as F
sys.dont_write_bytecode = True
sys.path.insert(0, '..')
from gscore import gs_list
random.seed(1516)
ns = [int(x) for x in sys.argv[1].split(',')]; nM = int(sys.argv[2]); CLO = F(sys.argv[3]); CHI = F(sys.argv[4])
def lcm(a, b): return a * b // math.gcd(a, b)
def lcml(xs):
    l = 1
    for x in xs: l = lcm(l, x)
    return l
def cnt(p, x, M): return (x + M) // p - x // p
DC = {}
def dens(ms):
    key = tuple(sorted(ms))
    if key not in DC:
        tot = F(0)
        for r in range(len(ms) + 1):
            for S in itertools.combinations(ms, r): tot += F((-1) ** r, lcml(S))
        DC[key] = tot
    return DC[key]
def avoid_iv(a, b, ms): return sum(1 for t in range(a, b + 1) if all(t % d for d in ms))
def union_win(V, x, M):
    return sum((-1) ** (r + 1) * cnt(lcml(S), x, M) for r in range(1, len(V) + 1) for S in itertools.combinations(V, r))
tests = {}; fail = {}; worst = {}
def chk(nm, c, info=None, ratio=None):
    tests[nm] = tests.get(nm, 0) + 1
    if ratio is not None: worst[nm] = max(worst.get(nm, ratio), ratio)
    if not c:
        fail[nm] = fail.get(nm, 0) + 1
        if fail[nm] <= 3: print("FAIL", nm, info, flush=True)
for ms in itertools.combinations_with_replacement(range(2, 19), 4):
    chk('A1 f(4 moduli >= 2) >= 8/35', dens(list(ms)) >= F(8, 35), ms)
for ms in itertools.combinations_with_replacement(range(2, 9), 4):
    for e in range(1, 41):
        chk('A2 conditioning, 4 moduli', dens([d // math.gcd(d, e) for d in ms]) <= dens(list(ms)), (ms, e))
for top in range(6, 27):
    for S in itertools.combinations(range(2, top), 4):
        V = list(S) + [top]
        if any(b % a == 0 for a, b in itertools.combinations(V, 2)): continue
        chk('A3 F(5-antichain) >= 21/5 (max <= 26)', top * (1 - dens(V)) >= F(21, 5), V, ratio=-float(top * (1 - dens(V))))
for n in ns:
    Ms = sorted(set(math.ceil(CLO * n * n) + ((math.ceil(CHI * n * n) - math.ceil(CLO * n * n)) * j) // nM for j in range(nM)))
    for M in Ms:
        G = gs_list(M, 2 * n - 2); tau = F(M, 2 * n)
        small = set(); big = {}; cof = {}
        for a in G:
            b = next(d for d in range(1, a + 1) if a % d == 0 and d > tau); c = a // b
            if b < 2 * n:
                small.add(b)
                if c > tau: small.add(c)
            else:
                q = next(p for p in range(2, b + 1) if b % p == 0); big[b] = b // q; cof.setdefault(b, []).append(c)
        small = sorted(small); bigs = sorted(big)
        wins = [0, -1, -(M // 2), -(M // 3), random.randrange(10 ** 9), random.randrange(10 ** 12)]
        sets5 = set()
        for _ in range(4000):
            if len(small) < 5: break
            Q = tuple(sorted(random.sample(small, 5)))
            if not any(b % a == 0 for a, b in itertools.combinations(Q, 2)): sets5.add(Q)
        for Q in list(sets5)[:120]:
            Fv = Q[-1] * (1 - dens(list(Q)))
            chk('K5a F >= 21/5', Fv >= F(21, 5), Q)
            for x in wins:
                U = union_win(list(Q), x, M)
                chk('K5b union > F M/v5 - 31', U > Fv * F(M, Q[-1]) - 31, (n, M, Q, x))
                chk('K5c union > (21/5)M/(2n-1) - 31', U > F(21 * M, 5 * (2 * n - 1)) - 31, (n, M, Q, x), ratio=float((F(21 * M, 5 * (2 * n - 1)) - 31) / U))
        sets4 = set()
        for _ in range(3000):
            if len(small) < 4: break
            Q = tuple(sorted(random.sample(small, 4)))
            if not any(b % a == 0 for a, b in itertools.combinations(Q, 2)): sets4.add(Q)
        for V in list(sets4)[:60]:
            mods = {b: [v // math.gcd(v, b) for v in V] for b in bigs}; dl = {b: dens(mods[b]) for b in bigs}
            for v, w in itertools.combinations(V, 2):
                for x in wins[:3]: chk('D4a |S(v)∩S(w)| < 1 + y_v/3', cnt(lcm(v, w), x, M) < 1 + F(M, 3 * v), (n, M, v, w, x))
            for b in bigs:
                s = big[b]; y = M // b
                chk('D4b d >= 2, delta >= 8/35', all(d >= 2 for d in mods[b]) and dl[b] >= F(8, 35), (n, M, V, b))
                chk('D4b Lemma A (cofactors avoid moduli, in [s,y])', all(s <= c <= y and all(c % d for d in mods[b]) for c in cof[b]), (n, M, V, b))
                for x in wins:
                    Sp = avoid_iv(x // b + 1, (x + M) // b, mods[b])
                    chk('D4c spare > delta(s-1) - 15', Sp - len(cof[b]) > dl[b] * (s - 1) - 15, (n, M, V, b, x))
            bb = bigs if len(bigs) <= 10 else random.sample(bigs, 10)
            for x in wins[:3]:
                for i, bi in enumerate(bb):
                    for bj in bb[i + 1:]:
                        g = math.gcd(bi, bj); l = bi * bj // g; Gm = F(M * g, bi * bj)
                        u0 = x // l + 1; u1 = (x + M) // l
                        m2 = [v // math.gcd(v, l) for v in V]; ov = avoid_iv(u0, u1, m2); dp = dens(m2)
                        chk('D4d delta\' <= min delta', dp <= min(dl[bi], dl[bj]), (n, M, V, bi, bj))
                        chk('D4d overlap < delta\' L\' + 15', ov < dp * (u1 - u0 + 1) + 15, (n, M, V, bi, bj, x))
                        chk('D4d overlap <= min delta G + 16', ov <= min(dl[bi], dl[bj]) * Gm + 16, (n, M, V, bi, bj, x))
print("tests:", dict(sorted(tests.items())))
print("total tests:", sum(tests.values()))
print("failures:", fail if fail else 0)
print("max ratios:", worst)
