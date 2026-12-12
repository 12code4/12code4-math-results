# below23: polynomial rows at M = ceil(c n^2), exact integers; each condition is increasing in M.  Least n0 such that
# the condition holds for every n in [n0, N] (exact scan), N = 60000; beyond N every condition is c^a n^b >= (lower
# degree polynomial) with the ratio increasing in n (as in band070/hall_small.py), so the scan value is the threshold.
#  S1, Ch, HSL (S30 Lemma HSL: m' <= 3 with D_A <= 1, and P2L), K4 (S30/Thm 12), K5 / K5' (Thm 12/13), split
#  (2M >= n(n+3): S30 section 1, k <= n+1 => D <= 1),
#  new [sketch] Hall-for-small-values variants (note section 3.3 of below23-plan):
#   HS4L  (m' = 4, D_A <= 1):  a* >= 2(2n-1)                              <=>  M^3 >= 8 n (2n-1)^4
#   HS2L3 (m' = 2, D_A <= 3):  a* >= 2n-1 and floor(a*/sqrt M) >= 3       <=>  ... and M^2 >= 18 n (2n-1)^2
#   HS3L3 (m' = 3, D_A <= 3):  a* >= 2n-1 and floor(a*/sqrt M) >= 4       <=>  ... and M^2 >= 32 n (2n-1)^2
#   HS4L3 (m' = 4, D_A <= 3):  a* >= 2(2n-1) and floor(a*/sqrt M) >= 8    <=>  M^3 >= 8n(2n-1)^4 and M^2 >= 128 n (2n-1)^2
#  and Thm 13's HS_D (one value counted): M^3 >= 2n(2n-1)^4 (D + E_m')^2, for (m', D) = (3,1),(4,1),(3,3),(4,3).
# a* = M^(3/2) / ((2n-1) sqrt(2n));  floor(a*/x) >= K  <=>  M^3 >= 2n (2n-1)^2 K^2 x^2.
# usage: poly.py c [c ...]
import sys
from fractions import Fraction as F
def conds(c, n):
    M = -((-c.numerator * n * n) // c.denominator); a = 2 * n - 1
    hs = lambda K: M ** 3 >= 2 * n * a ** 4 * K * K
    return {'S1': M * M >= 2 * n * a * a, 'Ch': M ** 3 >= (2 * n) ** 3 * a * a,
            'HSL': hs(1) and M * M >= 8 * n * a * a,
            'HS4L': hs(2), 'HS2L3': hs(1) and M * M >= 18 * n * a * a, 'HS3L3': hs(1) and M * M >= 32 * n * a * a,
            'HS4L3': hs(2) and M * M >= 128 * n * a * a,
            'HSD(3,1)': hs(4), 'HSD(4,1)': hs(8), 'HSD(3,3)': hs(6), 'HSD(4,3)': hs(10),
            'K4': 71 * M >= 20 * a * (n + 15), 'K4p': 71 * M >= 20 * a * (n + 17),
            'K5': 21 * M >= 5 * a * (n + 31), 'K5p': 21 * M >= 5 * a * (n + 33),
            'split': 2 * M >= n * (n + 3)}
if __name__ == '__main__':
    N = 60000
    for cs in sys.argv[1:]:
        c = F(cs); last = {}
        for n in range(2, N + 1):
            for k, v in conds(c, n).items():
                if not v: last[k] = n
        print('c=%s (%.5f): ' % (cs, float(c)) + ', '.join('%s %s' % (k, (last[k] + 1) if k in last and last[k] < N else
              ('never<=%d' % N if k in last else 2)) for k in conds(c, 10)), flush=True)
