# d4l guards (exact integers / Fractions): the q = 4 ingredients of row D4L that are new relative to S30 / Theorem 12.
# For random 4-antichains V of integers in (tau, 2n) (tau = M/(2n); small values), random windows I = [w+1, w+M]:
#   K4w : |U_V cap I| > (71/20) M/(2n-1) - 15                     (Lemma K4 window form -> k_lo = (71/20) y_o - 14)
#   VVs : sum_{v != w ordered} M/lcm(v, w) <= (6/7) y_V              (Lemma VV*, q = 4)
#   CAP : |U_V cap I| > (4/7) y_V - 10                              (VV* consequence (a) -> cap y_V < (7/4)(k + 9))
#   YM  : y_V >= 4 M/(2n-1) = y_m
#   HS4L: v_i, 2 v_i (i = 1..4) are 8 distinct elements of U0_V cap [1, 2(2n-1)]
# For random big beta (>= 2n, divisible by no v in V):
#   DEL : f(d_v : v in V) >= 8/35 with d_v = v/gcd(v, beta) >= 2   (Lemma F(i), m = 4)
#   WIN : for random intervals J: |#avoid(J) - f|J|| < 15, #avoid(J) - #avoid([1,|J|]) >= -8, #avoid([1,N]) > f N - 7
#         (Lemma F(iv), m = 4: e = 8 + 7 = 15, u = 15 + 1 = 16)
#   COND: f(d_v/gcd(d_v, e)) <= f(d_v) for random e (Lemma F(iii), conditioning; overlaps' delta' <= min delta)
# usage: g_d4l.py n1,n2,... trials_per_n seed
import sys, math, random
from fractions import Fraction as F
from itertools import combinations
def lcm(a, b): return a // math.gcd(a, b) * b
def dens(ds):
    tot = F(0)
    for r in range(0, len(ds) + 1):
        for S in combinations(ds, r):
            L = 1
            for d in S: L = lcm(L, d)
            tot += F((-1) ** r, L)
    return tot
def avoid(ds, a, b):  # # t in [a, b] divisible by none of ds
    return sum(1 for t in range(a, b + 1) if all(t % d for d in ds))
def union_count(V, w, M):
    lo, hi = w + 1, w + M; tot = 0
    for r in range(1, len(V) + 1):
        for S in combinations(V, r):
            L = 1
            for d in S: L = lcm(L, d)
            tot += (-1) ** (r + 1) * (hi // L - (lo - 1) // L)
    return tot
def antichain(V): return all(a % b and b % a for a, b in combinations(V, 2))
if __name__ == '__main__':
    ns = [int(x) for x in sys.argv[1].split(',')]; trials = int(sys.argv[2]); rnd = random.Random(int(sys.argv[3]))
    cnt = {}; worst = {}; fails = []
    def rec(name, ok, ratio=None):
        cnt[name] = cnt.get(name, 0) + 1
        if ratio is not None: worst[name] = max(worst.get(name, 0), float(ratio))
        if not ok: fails.append(name)
    for n in ns:
        for _ in range(trials):
            c = F(rnd.randint(4800, 6700), 10000); M = math.ceil(c * n * n); tau = F(M, 2 * n); yo = F(M, 2 * n - 1)
            lo = math.floor(tau) + 1
            while True:
                V = sorted(rnd.sample(range(lo, 2 * n), 4))
                if antichain(V): break
            yV = sum(F(M, v) for v in V)
            vv = sum(F(M, lcm(a, b)) for a in V for b in V if a != b)
            rec('VVs', vv <= F(6, 7) * yV, vv / yV)
            rec('YM', yV >= 4 * yo)
            dbl = set(V) | {2 * v for v in V}
            rec('HS4L', len(dbl) == 8 and max(dbl) <= 2 * (2 * n - 1))
            for w in (0, -1, -(M // 2), -(M // 3), rnd.randint(-10 * M, 10 * M)):
                u = union_count(V, w, M)
                rec('K4w', u > F(71, 20) * yo - 15, (F(71, 20) * yo - 15) / u)
                rec('CAP', u > F(4, 7) * yV - 10, (F(4, 7) * yV - 10) / u)
            for _b in range(3):
                while True:
                    beta = rnd.randint(2 * n, 40 * n)
                    if all(beta % v for v in V): break
                ds = [v // math.gcd(v, beta) for v in V]
                f = dens(ds); rec('DEL', min(ds) >= 2 and f >= F(8, 35), F(8, 35) / f)
                for _j in range(2):
                    a = rnd.randint(1, 50 * n); Lj = rnd.randint(1, 3 * n)
                    av = avoid(ds, a, a + Lj - 1); av1 = avoid(ds, 1, Lj)
                    rec('WIN', abs(av - f * Lj) < 15 and av - av1 >= -8 and av1 > f * Lj - 7)
                e = rnd.randint(2, 60); f2 = dens([d // math.gcd(d, e) for d in ds])
                rec('COND', f2 <= f)
    print('d4l guards: n in %s, %d trials per n; tests per kind: %s' % (ns, trials, cnt))
    print('  max ratios (bound / true): ' + ', '.join('%s %.4f' % (k, v) for k, v in sorted(worst.items())))
    print('  FAILURES: %d %s' % (len(fails), sorted(set(fails))))
