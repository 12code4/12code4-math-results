# hall18: counting part of Theorem 10 (m >= 3 small values, l >= 2 of them in (M/k, k)) with two new ingredients
# (notes.md, section 3), exact integers at M = ceil(c n^2) (every option is increasing in M):
#  (Dp) D <= p l - p(p-1)/2, p = #(V_low ∩ (M/k, sqrt M]); so k <= k_p := min(2n, n + p l - p(p-1)/2).
#  (CS) Cauchy-Schwarz in one bin of ratio A/(A-1): K values v_1 < ... < v_K <= X in such a bin give
#       |U| > F(K, A, X) = (M K/X - K)^2 / (M K/X + K^2 + 2 M floor(K^2/4)/((A-1) X)).
# Options for (l, p, m) at k = k_p (need a lower bound > k - 1 for |U_V|):
#  old:  pair, triple, I_A-low, I_A-all (as m3gen.py of Theorem 10);
#  new:  CS-low (bins of (M/k, k), K = ceil(l/B), X = k-1... values < k so X = k - 1),
#        CS-all (bins of (tau, 2n), K = ceil(m/B), X = 2n - 1),
#        if p >= 2, with s = isqrt(M) (values of V' are <= s):  pair-p (2M >= s (k+2)),
#        CS-p (bins of (M/k, s], K = ceil(p/B), X = s), I_A-p (Lemma I_A on those bins, 1/v_j >= 1/s).
# usage: m3new.py c Aall lo hi [step]  -> last failure in [lo, hi] (every n if step omitted)
import sys, math
from fractions import Fraction as F
from functools import lru_cache
AMAX = 40
@lru_cache(maxsize=None)
def bins(num, den, A):
    # least B >= 0 with (A/(A-1))^B >= num/den   (ratio of the interval)
    B = 0; a, b = 1, 1
    while a * den < num * b: a *= A; b *= (A - 1); B += 1
    return B
def cK(K, A): return F(K) - F(K * (K - 1), 2 * A)
def cs_ok(M, K, A, X, k):
    # F(K, A, X) > k - 1, exact; needs M > X
    if K < 2 or M <= X: return False
    q = K * K // 4
    return (A - 1) * K * K * (M - X) ** 2 > (k - 1) * X * ((A - 1) * M * K + (A - 1) * K * K * X + 2 * M * q)
def ia_ok(Mfrac_over, K, A, k):   # (M/X) c_K - K(K+1)/2 > k - 1, Mfrac_over = M/X as Fraction
    return Mfrac_over * cK(K, A) - F(K * (K + 1), 2) > k - 1
def setup(c, Aall):
    B = 0
    while F(Aall, Aall - 1) ** B < F(4) / c: B += 1
    return B, B * (Aall - 1) + 1
def cheap(n, c, Aall):
    M = -((-c.numerator * n * n) // c.denominator)
    B, m1 = setup(c, Aall)
    d = {}
    d['S1'] = M * M >= 2 * n * (2 * n - 1) ** 2
    d['Ch'] = M ** 3 >= (2 * n) ** 3 * (2 * n - 1) ** 2
    d['P2'] = M * M >= 32 * n * (2 * n - 1) ** 2
    d['m3_l01'] = 3 * M >= 2 * n * (n + 1) and 21 * M >= 16 * n * (n + 6)
    d['mbig'] = (Aall + 1) * F(M, 4 * n) - F(Aall * (Aall + 1), 2) >= 2 * n - 1
    return d, M, m1
def free_ok(n, M, l, m, k, new=True):
    """options that do not use p; all decreasing in k."""
    if 2 * M >= (k - 1) * (k + 2): return 'pair'
    if l >= 3 and k * k <= 3 * M and 21 * M >= 8 * k * (k + 5): return 'triple'
    for A in range(2, AMAX + 1):
        Bl = bins(k * k, M, A); KK = min(A, -(-l // Bl)) if Bl > 0 else min(A, l)
        if KK >= 2 and ia_ok(F(M, k), KK, A, k): return 'IA-low'
        Ba = bins(4 * n * n, M, A); KK = min(A, -(-m // Ba))
        if KK >= 2 and ia_ok(F(M, 2 * n), KK, A, k): return 'IA-all'
    if new:
        for A in range(2, AMAX + 1):
            Bl = bins(k * k, M, A); K = -(-l // Bl) if Bl > 0 else l
            if cs_ok(M, K, A, k - 1, k): return 'CS-low'
            Ba = bins(4 * n * n, M, A); K = -(-m // Ba)
            if cs_ok(M, K, A, 2 * n - 1, k): return 'CS-all'
    return None
def p_ok(n, M, p, k):
    """options using the p values of V_low that are <= sqrt(M) (p >= 2)."""
    s = math.isqrt(M)
    if 2 * M >= s * (k + 2): return 'pair-p'
    for A in range(2, AMAX + 1):
        # bins of ratio A/(A-1) covering (M/k, s]: least B with (A/(A-1))^B >= s k / M
        Bp = bins(s * k, M, A)
        K = -(-p // Bp) if Bp > 0 else p
        if cs_ok(M, K, A, s, k): return 'CS-p'
        KK = min(A, K)
        if KK >= 2 and ia_ok(F(M, s), KK, A, k): return 'IA-p'
    return None
def m3(n, c, Aall, new=True, trace=False):
    d, M, m1 = cheap(n, c, Aall)
    worst = None
    for l in range(2, m1):
        m = max(l, 3)
        kfull = min(2 * n, n + l * (l + 1) // 2)
        if free_ok(n, M, l, m, kfull, new): continue
        if not new: return (m, l, None)
        # largest p whose k_p passes the p-free options (k_p increasing in p)
        for p in range(0, l + 1):
            k = min(2 * n, n + p * l - p * (p - 1) // 2)
            if free_ok(n, M, l, m, k, new): continue
            if p >= 2 and p_ok(n, M, p, k): continue
            return (m, l, p)
    return None
def allok(n, c, Aall, new=True):
    d, M, m1 = cheap(n, c, Aall)
    return all(d.values()) and m3(n, c, Aall, new) is None, d
if __name__ == "__main__":
    c = F(sys.argv[1]); Aall = int(sys.argv[2]); lo, hi = int(sys.argv[3]), int(sys.argv[4])
    B, m1 = setup(c, Aall)
    last = None; first = None
    for n in range(lo, hi + 1):
        good, d = allok(n, c, Aall)
        if good and first is None: first = n
        if not good: last = n; first = None
    print('c', c, 'Aall', Aall, 'B', B, 'm1', m1, '| scan', lo, hi, 'all ok from', first, 'last fail', last, flush=True)
    if last is not None:
        good, d = allok(last, c, Aall); print('  at', last, 'failing', [x for x, v in d.items() if not v], 'm3', m3(last, c, Aall))
