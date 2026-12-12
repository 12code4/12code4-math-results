# hall16 guards for Prop L2 (l = 2) on real GS(M; 2n-2), exact integers/Fractions.
# usage: g16.py nlist LO HI nM reps
import sys, math, random
from fractions import Fraction as F
sys.dont_write_bytecode = True
sys.path.insert(0, '..')
from gscore import gs_list, is_gs, primes_upto, factor, divisors
ns = [int(x) for x in sys.argv[1].split(',')]; LO = F(sys.argv[2]); HI = F(sys.argv[3]); nM = int(sys.argv[4]); reps = int(sys.argv[5])
rnd = random.Random(16); tests = fails = 0; cnt = {}
def bad(name, *a):
    global fails; fails += 1; print('FAIL', name, *a, flush=True)
def t(name, cond, *a):
    global tests; tests += 1; cnt[name] = cnt.get(name, 0) + 1
    if not cond: bad(name, *a)
def lcmL(L):
    r = 1
    for x in L: r = r * x // math.gcd(r, x)
    return r
def minwin(Vm, M):     # exact min over all windows of |U_V cap I| when lcm small, else 400 sampled windows
    L = lcmL(Vm)
    if L <= 200000:
        ind = [1 if any(x % v == 0 for v in Vm) else 0 for x in range(L + M)]
        s = sum(ind[1:M + 1]); best = s
        for x in range(1, L):
            s += ind[x + M] - ind[x]; best = min(best, s)
        return best, True
    best = None
    for _ in range(400):
        X = rnd.randrange(10 ** 15); s = sum(1 for x in range(X + 1, X + M + 1) if any(x % v == 0 for v in Vm))
        best = s if best is None else min(best, s)
    return best, False
hs_slack_min = None
for n in ns:
    r = 2 * n - 2; ps = primes_upto(r)
    Ms = [M for M in range(math.ceil(LO * n * n), math.ceil(HI * n * n)) if is_gs(M, M, r, ps)]
    if not Ms: continue
    pick = sorted(set(Ms[(len(Ms) - 1) * i // max(1, nM - 1)] for i in range(nM)))
    for M in pick:
        G = gs_list(M, r); tau = F(M, 2 * n); astar = None
        hard = {}
        for a in G:
            b = min(d for d in divisors(factor(a, ps)) if d > tau); c = a // b
            hard[a] = [x for x in (b, c) if x > tau]
        small = sorted(set(x for a in G for x in hard[a] if x < 2 * n))
        # G1: two small hard pieces x <= y: x^2 <= M; for every k >= n with x, y > M/k: x, y < k
        for a in G:
            h = hard[a]
            if len(h) == 2 and max(h) < 2 * n:
                x, y = sorted(h); t('G1_sqrt', x * x <= M, n, M, a)
                for k in range(n, n + 4):
                    if x * k > M and y * k > M: t('G1_k', x < k and y < k, n, M, a, k)
        pairs = [(p, q) for i, p in enumerate(small) for q in small[i + 1:] if p * q <= M]
        for (p, q) in pairs:
            for _ in range(reps):
                extra = rnd.sample(small, min(len(small), rnd.randint(1, 6)))
                V = sorted(set([p, q] + extra))
                for k in range(n, n + 4):
                    if any(v * k <= M for v in V): continue            # all values > M/k (violator property)
                    Vlow = [v for v in V if v < k]
                    if sorted(Vlow) != [p, q]: continue
                    Vs = set(V)
                    Dv = [a for a in G if len(hard[a]) == 2 and all(x in Vs for x in hard[a])]
                    t('L2_D<=3', len(Dv) <= 3, n, M, V, k, Dv)
                    t('L2_pieces_in_Vlow', all(set(hard[a]) <= {p, q} for a in Dv), n, M, V, k)
                    Vmin = [v for v in V if not any(u != v and v % u == 0 for u in V)]
                    mp = len(Vmin)
                    U0 = [x for x in range(1, M + 1) if any(x % v == 0 for v in Vmin)]
                    dem = sum(sum(1 for x in hard[a] if x in Vs) for a in G)
                    # own-element count with a* = M sqrt(tau)/(2n-1): elements are multiples of V in (a*, M]
                    above = [x for x in U0 if F(x * x) * (2 * n - 1) ** 2 > M * M * tau]
                    t('L2_own_element', dem <= len(above) + len(Dv), n, M, V)
                    t('L2_elements_above_astar', all(F(a * a) * (2 * n - 1) ** 2 > M * M * tau for a in G
                                                      if any(x in Vs for x in hard[a])), n, M, V)
                    mw, exact = minwin(Vmin, M)
                    E = 2 ** (mp - 1) - 1
                    t('L2_window_loss', mw >= len(U0) - E, n, M, Vmin, mw, len(U0))
                    sl = (len(U0) - len(above)) - E - len(Dv)
                    hs_slack_min = sl if hs_slack_min is None else min(hs_slack_min, sl)
                    if mp >= 5:
                        W = sorted(rnd.sample(Vmin, 5)); mw5, _ = minwin(W, M)
                        t('K5_window', F(mw5) > F(21, 5) * F(M, 2 * n - 1) - 31, n, M, W, mw5)
                    if exact: t('GS_Hall_small_alone_when_HS_slack>=0', sl < 0 or dem <= mw, n, M, V)
        print('n', n, 'M', M, 'M/n^2 %.3f' % (M / n / n), '|GS|', len(G), 'small', len(small), 'pairs pq<=M', len(pairs),
              'cum tests', tests, 'fails', fails, flush=True)
print('tests', tests, 'fails', fails, cnt, '| min HS slack (|U0 cap [1,a*]| - E - D; negative = HS hypothesis not met at this n):', hs_slack_min)
