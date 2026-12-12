# half: analytic tail of LOC_3 (note notes/half-claude-2026-12-04.md, section 5), exact rationals.
# Claim: for n >= N_t and every M >= c n^2, every violator with m >= 3 has k <= n + 3, and D, D_A <= 3 for it.
# Ingredients (S27, notes/counting-lower-claude-2026-12-04.md): Lemma L2, Lemma D3 (D <= 1 + N1 + N2(N2+1)/2,
# N1 = #values in (2M/(k+2), k-1], N2 = #values in (2M/(k+2), (k+2)/2)), Lemma CB (K values in a bin give
# |U| > CS(K) = K^2 t^2/(K t + K(K-1) + 2 t q h), q = floor(K^2/4), increasing in t, decreasing in h), and S27 sec. 6.
# Fix r > 1, K >= 2, B1 least with r^B1 > 2/c, B2 least with r^B2 > 1/c; H := D_0 := 1 + B1 (K-1).
#  Region 2 (k >= n + H + 1):  N1 <= B1 (K-1) (S27 bins; T1a, T2);  N2 <= b(K-1) with b = b(k) least with
#    r^b >= (k+2)^2/(4M) (<= B2 by T1b);  so D <= D_b = 1 + B1(K-1) + C(b(K-1)+1, 2).  For b = 0: D <= H <= k-n-1.
#    For b >= 1: (k+2)^2 > 4 M r^(b-1) >= 4 c n^2 r^(b-1), so D_b <= k - n - 1 follows from
#      (R2_b)  4 c r^(b-1) n^2 >= (n + D_b + 3)^2          (ratio monotone in n: checked at N).
#  Region 1 (n+4 <= k <= n+H, and the D_A step k = n+3):  N2 = 0 if (R1a) 4 c n^2 >= (n + H + 2)^2 (monotone);
#    N1 <= K'-1 (K' = k-n-1) from the single bin (floor(2M/(k+2)), k-1] with t >= t0 = c n^2/(n+H-1) - 1,
#    h <= h0 = (n+H-1)(n+H+2)/(2 c n^2) - 1; with q <= K'^2/4 the condition CS(K') >= n + K' follows from
#      g(K') = K' t^2 - (n+K')(t + K' - 1 + t K' h/2) >= 0, concave in K' -> endpoints K' = 3, H - 1.
#    For n >= N: t0(n)/n increasing, h0(n) decreasing, so t >= al n (al = t0(N)/N), h <= be (= h0(N)); then
#      (R1b_K')  K'^2 al^2 n^2 - (n + K')(K' al n + K'(K'-1) + al n K'^2 be/2) >= 0,  quadratic in n, checked: lead > 0,
#      vertex <= N, value at N >= 0.   D_A: k = n+3 needs CS(3) >= n+2 at the same t, h bounds: implied by K' = 3.
# usage: tail3.py c
import sys, math
from fractions import Fraction as F
def sqrt_ok(N, lead, D):   # 4 c r^(b-1) N^2 >= (N + D)^2 given as lead = 4 c r^(b-1)
    return lead * N * N >= (N + D) ** 2
def quad_ok(a2, a1, a0, N):
    return a2 > 0 and F(-a1, 1) / (2 * a2) <= N and a2 * N * N + a1 * N + a0 >= 0
def conds(c, r, K, N):
    q = K * K // 4
    B1 = 0
    while r ** B1 <= 2 / c: B1 += 1
    B2 = 0
    while r ** B2 <= 1 / c: B2 += 1
    H = 1 + B1 * (K - 1)
    # S27 T1, T2 at N (T1 monotone; T2 quadratic past vertex)
    if not r ** B1 >= (2 / c) * (1 + F(1, N)): return None
    if not r ** B2 >= (1 + F(3, N)) / c: return None
    al2, be2 = c / 2, F(-1); h = r - 1
    P = K * al2 + 2 * q * h * al2; Qq = K * be2 + K * (K - 1) + 2 * q * h * be2
    a2 = K * K * al2 * al2 - 2 * P; a1 = 2 * K * K * al2 * be2 - (2 * Qq - P); a0 = K * K * be2 * be2 + Qq
    if not quad_ok(a2, a1, a0, N): return None
    # region 2, b = 1..B2
    for b in range(1, B2 + 1):
        Db = 1 + B1 * (K - 1) + (b * (K - 1) + 1) * (b * (K - 1)) // 2
        if not sqrt_ok(N, 4 * c * r ** (b - 1), Db + 3): return None
    # region 1
    if not 4 * c * N * N >= (N + H + 2) ** 2: return None
    t0 = c * N * N / (N + H - 1) - 1; al = t0 / N; be = F((N + H - 1) * (N + H + 2), 1) / (2 * c * N * N) - 1
    if t0 < 1: return None
    for Kp in sorted({3, H - 1}):
        A2 = Kp * Kp * al * al - Kp * al - al * Kp * Kp * be / 2
        A1 = -(Kp * (Kp - 1) + Kp * Kp * al + al * Kp ** 3 * be / 2)
        A0 = -Kp * Kp * (Kp - 1)
        if not quad_ok(A2, A1, A0, N): return None
    return dict(B1=B1, B2=B2, H=H, Dmax=1 + B1 * (K - 1) + (B2 * (K - 1) + 1) * (B2 * (K - 1)) // 2)
def best(c):
    res = None
    for r in [F(100 + i, 100) for i in range(2, 31)]:
        for K in range(3, 80):
            # least N (binary search; every condition is monotone in N once it holds -- re-verified at the end)
            lo, hi = 10, 10 ** 7
            if conds(c, r, K, hi) is None: continue
            while hi - lo > 1:
                mid = (lo + hi) // 2
                if conds(c, r, K, mid) is None: lo = mid
                else: hi = mid
            if res is None or hi < res[0]: res = (hi, r, K, conds(c, r, K, hi))
    return res
if __name__ == '__main__':
    c = F(sys.argv[1]); N, r, K, info = best(c)
    assert conds(c, r, K, N) is not None
    print('LOC_3 tail c=%s: N_t = %d (r = %s, K = %d, %s): for every n >= N_t and M >= c n^2, every violator with m >= 3 '
          'has k <= n + 3 and D, D_A <= 3' % (c, N, r, K, info), flush=True)
