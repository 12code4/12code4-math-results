# Item 5 guards (exact integers / Fractions): for random n, M in the bands, random antichain triples V of values
# in a GS-like range of small values (<= 2n - 1) and random windows I = (a, a + M]:
#  G1 (VV3 window form): |U_V cap I| > (22/31) y_V - 7, and the cap y_V < (31/22)(k + 6) for k = |U_V cap I| + 1;
#  G2 (VVsigma, M form): sum_{ordered} M/lcm(v, w) <= Rhat(y_V/y_o) y_V, y_o = M/(2n - 1);
#  G3 (exact inclusion-exclusion count) equals a direct count (sanity of the counting).
# Small values are drawn from the actual small-value set of GS(M; 2n-2) restricted to (tau, 2n), via feas-style
# definition is not needed for these number-theoretic inequalities; we draw from (M/(2n), 2n) as the rows do.
import random, sys
from fractions import Fraction as F
from math import gcd
random.seed(int(sys.argv[1]) if len(sys.argv) > 1 else 1)
NT = int(sys.argv[2]) if len(sys.argv) > 2 else 200000
def lcm(a, b): return a // gcd(a, b) * b
RH = [(F(29, 8), F(11, 25)), (F(19, 4), F(16, 29)), (F(31, 6), F(12, 19)), (None, F(20, 31))]
def rhat(s):
    for t, R in RH:
        if t is None or s < t: return R
def cnt(m, a, M): return (a + M) // m - a // m          # multiples of m in (a, a+M]
fails = [0, 0, 0]; worst = [F(0), F(0)]; tests = 0
for _ in range(NT):
    n = random.randint(16, 400)
    c = random.choice([F(3, 5), F(13, 20)])
    M = random.randint(-(-c.numerator * n * n // c.denominator), (F(2, 3) * n * n).__floor__())
    tau = F(M, 2 * n)
    lo = int(tau) + 1; hi = 2 * n - 1
    if hi - lo < 3: continue
    v = sorted(random.sample(range(lo, hi + 1), 3))
    if v[1] % v[0] == 0 or v[2] % v[0] == 0 or v[2] % v[1] == 0: continue
    a = random.randint(0, 10 ** 9)
    l12, l13, l23 = lcm(v[0], v[1]), lcm(v[0], v[2]), lcm(v[1], v[2]); l3 = lcm(l12, v[2])
    U = sum(cnt(x, a, M) for x in v) - cnt(l12, a, M) - cnt(l13, a, M) - cnt(l23, a, M) + cnt(l3, a, M)
    # direct count for small M only
    if M < 20000:
        Ud = sum(1 for x in range(a + 1, a + M + 1) if x % v[0] == 0 or x % v[1] == 0 or x % v[2] == 0)
        if Ud != U: fails[2] += 1
    yV = sum(F(M, x) for x in v)
    if not U > F(22, 31) * yV - 7: fails[0] += 1
    k = U + 1
    if not yV < F(31, 22) * (k + 6): fails[0] += 1
    worst[0] = max(worst[0], (F(22, 31) * yV - 7) / U if U else F(0))
    S = 2 * (F(M, l12) + F(M, l13) + F(M, l23)); yo = F(M, 2 * n - 1)
    bound = rhat(yV / yo) * yV
    if S > bound: fails[1] += 1
    worst[1] = max(worst[1], S / bound)
    tests += 1
print('tests %d: G1 (VV3 window + cap) fails %d, G2 (VVsigma M-form) fails %d, G3 (count) fails %d; '
      'max (22/31 yV - 7)/|U cap I| = %.4f, max VV/(Rhat yV) = %.4f' % (tests, fails[0], fails[1], fails[2],
                                                                     float(worst[0]), float(worst[1])))
