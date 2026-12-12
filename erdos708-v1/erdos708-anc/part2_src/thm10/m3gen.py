# hall13: counting parts of Theorem 10 at M = ceil(c n^2) (all conditions increasing in M), exact integers/Fractions.
#  S1, Ch, P2 (Hall for small values alone); m>=3 with l<=1 (Triple''); m >= m1 (Lemma I_A, A=Aall);
#  3 <= m < m1, l >= 2: pair / triple / I_A-low / I_A-all options at k* = min(2n, n + l(l+1)/2), worst m = max(l,3).
# usage: m3gen.py c Aall lo hi    -> last failure in [lo,hi]; and the analytic tail point for the pair option.
import sys, math
from fractions import Fraction as F
def bins(rho, A):
    B = 0
    while F(A, A - 1) ** B < rho: B += 1
    return B
def cK(K, A): return K - F(K * (K - 1), 2 * A)
def setup(c, Aall):
    B = bins(F(4) / c, Aall)                  # bins of ratio A/(A-1) cover (tau,2n) since 2n/tau = 4n^2/M <= 4/c
    return B, B * (Aall - 1) + 1
def cheap(n, c, Aall):
    M = -((-c.numerator * n * n) // c.denominator)   # ceil(c n^2)
    B, m1 = setup(c, Aall)
    d = {}
    d['S1'] = M * M >= 2 * n * (2 * n - 1) ** 2
    d['Ch'] = M ** 3 >= (2 * n) ** 3 * (2 * n - 1) ** 2
    d['P2'] = M * M >= 32 * n * (2 * n - 1) ** 2
    d['m3_l01'] = 3 * M >= 2 * n * (n + 1) and 21 * M >= 16 * n * (n + 6)
    d['mbig'] = (Aall + 1) * F(M, 4 * n) - F(Aall * (Aall + 1), 2) >= 2 * n - 1
    return d, M, m1
def m3(n, c, Aall):
    d, M, m1 = cheap(n, c, Aall)
    for l in range(2, m1):
        m = max(l, 3)
        k = min(2 * n, n + l * (l + 1) // 2)
        if 2 * M >= (k - 1) * (k + 2): continue
        if l >= 3 and k * k <= 3 * M and 21 * M >= 8 * k * (k + 5): continue
        ok = False
        for A in range(2, 41):
            Bl = bins(F(k * k, M), A); KK = min(A, -(-l // Bl)) if Bl > 0 else min(A, l)
            if any(F(M, k) * cK(j, A) - F(j * (j + 1), 2) > k - 1 for j in range(2, KK + 1)): ok = True; break
        if not ok:
            for A in range(2, 41):
                Ba = bins(F(4 * n * n, M), A); KK = min(A, -(-m // Ba))
                if any(F(M, 2 * n) * cK(j, A) - F(j * (j + 1), 2) > k - 1 for j in range(2, KK + 1)): ok = True; break
        if not ok: return (m, l)
    return None
def allok(n, c, Aall):
    d, M, m1 = cheap(n, c, Aall)
    return all(d.values()) and m3(n, c, Aall) is None, d
if __name__ == "__main__":
    c = F(sys.argv[1]); Aall = int(sys.argv[2]); lo, hi = int(sys.argv[3]), int(sys.argv[4])
    B, m1 = setup(c, Aall); Dm = (m1 - 1) * m1 // 2
    # tail: pair option for every l <= m1-1 at k = n + Dm: (2c-1) n^2 - (2Dm+1) n - (Dm-1)(Dm+2) >= 0, increasing past vertex
    nt = None
    if 2 * c > 1:
        a = 2 * c - 1; n = max(1, math.ceil((2 * Dm + 1) / (2 * a)))
        while a * n * n - (2 * Dm + 1) * n - (Dm - 1) * (Dm + 2) < 0: n += 1
        nt = n
    last = None; first = None
    for n in range(lo, hi + 1):
        good, d = allok(n, c, Aall)
        if good and first is None: first = n
        if not good: last = n; first = None
    print('c', c, 'Aall', Aall, 'B', B, 'm1', m1, 'Dmax', Dm, '| scan', lo, hi, 'all ok from', first, 'last fail', last,
          '| pair-option tail from', nt, flush=True)
    if last is not None:
        good, d = allok(last, c, Aall); print('  at', last, 'failing', [x for x, v in d.items() if not v], 'm3', m3(last, c, Aall))
