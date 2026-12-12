# cntlow guards on real GS(M; 2n-2), exact integers/Fractions (note section 7).  Imports gscore.py read-only
# (HALL_DEC3 env var or ../ relative to this file).  Tests the steps of the new counting argument:
#  L2 : for a set V of small values and a window, every value but the least exceeds 2M/(|U_V| + 3)
#       (Lemma L2 with k = |U_V| + 1, the smallest k allowed);  and the pair bound |S(v) u S(w)| > 2M/w - 3
#  D3 : D_GS(V) (elements of GS with both hard pieces in V) <= 1 + N1 + N2(N2+1)/2 for k = |U_V| + 1 + extra
#       (N1 = #V in (2M/(k+2), k-1], N2 = #V in (2M/(k+2), ceil((k+2)/2) - 1]);  also D_GS(V) <= #{v<=w in V: vw <= M}
#  CB : Lemma CB  |union S(v_j)| > CS(K) and > BF(K) for K values in an integer bin (x, X] (real small values and
#       adversarial sets {g a})
#  K3 : triples: |S(v1) u S(v2) u S(v3)| > E M - 7;  E = 1/v3 + (1/v2)(1-1/b23) + (1/v1) f(b12, b13);
#       f >= (1-1/b12)(1-1/b13);  v3 E >= 8/3, and >= 11/4 unless v3/v2 >= 4/3 and v3/v1 >= 2
# usage: g_cnt.py n1,n2,.. nM CLO CHI
import sys, os, random, math
from fractions import Fraction as F
sys.dont_write_bytecode = True
sys.path.insert(0, os.environ.get('HALL_DEC3') or os.path.join(os.path.dirname(os.path.abspath(__file__)), '..'))
from gscore import gs_list
random.seed(1204)
ns = [int(x) for x in sys.argv[1].split(',')]; nM = int(sys.argv[2]); CLO = F(sys.argv[3]); CHI = F(sys.argv[4])
def lcm(a, b): return a // math.gcd(a, b) * b
def mults(p, x, M): return range((x // p + 1) * p, x + M + 1, p)
def union(vals, x, M):
    s = set()
    for v in vals: s.update(mults(v, x, M))
    return len(s)
def E3(v1, v2, v3):
    return (F(1, v1) + F(1, v2) + F(1, v3) - F(1, lcm(v1, v2)) - F(1, lcm(v1, v3)) - F(1, lcm(v2, v3))
            + F(1, lcm(lcm(v1, v2), v3)))
def fav(d1, d2): return 1 - F(1, d1) - F(1, d2) + F(1, lcm(d1, d2))
def capbounds(M, x, X, K):
    t = -(-M // X) - 1; q = K * K // 4; h = F(X - x - 1, x + 1)
    return (K * t) ** 2 / (K * t + K * (K - 1) + 2 * t * q * h), K * t - F(K * (K - 1), 2) - t * q * h
tests = {}; fail = {}; worst = {}
def chk(nm, c, info=None, ratio=None):
    tests[nm] = tests.get(nm, 0) + 1
    if ratio is not None: worst[nm] = max(worst.get(nm, ratio), ratio)
    if not c:
        fail[nm] = fail.get(nm, 0) + 1
        if fail[nm] <= 3: print("FAIL", nm, info, flush=True)
def k3_tests(tri, M, wins, tag):
    v1, v2, v3 = tri; E = E3(v1, v2, v3)
    b12 = v2 // math.gcd(v1, v2); b13 = v3 // math.gcd(v1, v3); b23 = v3 // math.gcd(v2, v3)
    seq = F(1, v3) + F(1, v2) * (1 - F(1, b23)) + F(1, v1) * fav(b12, b13)
    chk('K3 sequential formula for E', seq == E, tri)
    chk('K3 f(b12,b13) >= (1-1/b12)(1-1/b13)', fav(b12, b13) >= (1 - F(1, b12)) * (1 - F(1, b13)), tri)
    val = v3 * E
    chk('K3 v3 E >= 8/3', val >= F(8, 3), tri, ratio=float(F(8, 3) / val))
    if F(v3, v2) < F(4, 3) or F(v3, v1) < 2:
        chk('K3 v3 E >= 11/4 when (2,3,4)-shape excluded', val >= F(11, 4), tri, ratio=float(F(11, 4) / val))
    for x in wins:
        U = union(tri, x, M)
        chk('K3 |union| > E M - 7 (%s)' % tag, U > E * M - 7, (tri, x), ratio=float((E * M - 7) / U) if U else 0)
for n in ns:
    lo, hi = math.ceil(CLO * n * n), math.ceil(CHI * n * n) - 1
    Ms = sorted(set(lo + ((hi - lo) * j) // max(1, nM - 1) for j in range(nM)))
    for M in Ms:
        G = gs_list(M, 2 * n - 2); tau = F(M, 2 * n)
        small = set(); pairs2 = []
        for a in G:
            b = next(d for d in range(1, a + 1) if a % d == 0 and d > tau); c = a // b
            if b < 2 * n:
                small.add(b)
                if c > tau: small.add(c); pairs2.append((min(b, c), max(b, c)))
        small = sorted(small)
        if len(small) < 3: continue
        wins = [0, -1, -(M // 2), random.randrange(10 ** 9), random.randrange(10 ** 12)]
        # ---- L2, D3 on random subsets (biased to small values so that pairs vw <= M occur)
        lowish = [v for v in small if v * v <= 4 * M] or small
        for rep in range(25):
            pool = lowish if rep % 2 == 0 else small
            V = sorted(random.sample(pool, random.randint(2, min(len(pool), 12))))
            Dgs = sum(1 for (v, w) in pairs2 if v in V and w in V)
            npairs = sum(1 for i, v in enumerate(V) for w in V[i:] if v * w <= M)
            chk('D3 D_GS <= #{v<=w in V, vw <= M}', Dgs <= npairs, (n, M, V))
            for x in wins[:3]:
                U = union(V, x, M)
                chk('L2 second value > 2M/(|U|+3)', V[1] * (U + 3) > 2 * M, (n, M, V, x), ratio=float(F(2 * M, U + 3) / V[1]))
                for extra in (0, random.randint(0, 2 * n)):
                    k = U + 1 + extra
                    if k > 2 * n + 50: continue
                    mu = F(2 * M, k + 2); b2 = -(-(k + 2) // 2) - 1
                    N1 = sum(1 for v in V if mu < v <= k - 1); N2 = sum(1 for v in V if mu < v <= b2)
                    bd = 1 + N1 + N2 * (N2 + 1) // 2
                    chk('D3 D_GS <= 1 + N1 + N2(N2+1)/2 at k = |U|+1+extra', Dgs <= bd, (n, M, V, x, k), ratio=float(F(Dgs, bd)))
        # pair bound on random pairs
        for rep in range(20):
            v, w = sorted(random.sample(small, 2))
            for x in wins: chk('L2 pair |S(v) u S(w)| > 2M/w - 3', union((v, w), x, M) > F(2 * M, w) - 3, (n, M, v, w, x))
        # ---- CB: real small values in random integer bins (x, X]
        for rep in range(12):
            X = random.choice(small); x = random.randint(max(0, X // 3), X - 1)
            inb = [v for v in small if x < v <= X]
            if len(inb) < 2 or M <= X: continue
            K = random.randint(2, min(len(inb), 10)); vals = random.sample(inb, K)
            cs, bf = capbounds(M, x, X, K)
            for xw in wins[:3]:
                U = union(vals, xw, M)
                chk('CB real: |U| > CS(K)', U > cs, (n, M, x, X, vals, xw), ratio=float(cs / U))
                chk('CB real: |U| > BF(K)', U > bf, (n, M, x, X, vals, xw), ratio=float(bf / U) if bf > 0 else 0)
        for rep in range(12):
            g = random.randint(1, 40); base = random.randint(2, 80); K = random.randint(2, 8)
            span = random.randint(K, max(K, base))
            arr = sorted(random.sample(range(base, base + span), K)); vals = [g * a for a in arr]
            X = max(vals) + random.randint(0, g); x = min(vals) - random.randint(1, g)
            if x < 0 or M <= X: continue
            cs, bf = capbounds(M, x, X, K)
            for xw in wins:
                U = union(vals, xw, M)
                chk('CB adversarial {g a}: |U| > CS(K)', U > cs, (n, M, x, X, vals, xw), ratio=float(cs / U))
                chk('CB adversarial {g a}: |U| > BF(K)', U > bf, (n, M, x, X, vals, xw), ratio=float(bf / U) if bf > 0 else 0)
        # ---- K3 on real triples and on scaled shapes near 2n
        for rep in range(10):
            k3_tests(tuple(sorted(random.sample(small, 3))), M, wins[:3], 'real')
        for shape in ((2, 3, 4), (6, 8, 9), (4, 5, 6), (12, 15, 16), (3, 5, 6), (20, 24, 25)):
            g = (2 * n - 1) // shape[2]
            if g >= 1: k3_tests(tuple(g * s for s in shape), M, wins, 'shapes')
print("tests:", dict(sorted(tests.items())))
print("total tests:", sum(tests.values()))
print("failures:", fail if fail else 0)
print("max ratios:", {k: round(v, 4) for k, v in worst.items()})
