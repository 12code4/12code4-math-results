# band070: the polynomial rows (Hall for small values alone, and K4) at M = ceil(c n^2), exact integers.
# S1: M^2 >= 2n(2n-1)^2;  Ch: M^3 >= (2n)^3 (2n-1)^2;  HSL (= P2L = HS2L = HS3L of the note): M^3 >= 2n(2n-1)^4 and
# M^2 >= 8n(2n-1)^2;  old P2: M^2 >= 32n(2n-1)^2;  old HS3: M^3 >= 32n(2n-1)^4;  K4: 71M >= 20(2n-1)(n+15).
# Each is increasing in M.  Scan n in [2, N]; for n > N the closed forms of the note (section 3) apply.
import sys
from fractions import Fraction as F
def conds(c, n):
    M = -((-c.numerator * n * n) // c.denominator)
    return {'S1': M * M >= 2 * n * (2 * n - 1) ** 2, 'Ch': M ** 3 >= (2 * n) ** 3 * (2 * n - 1) ** 2,
            'HSL': M ** 3 >= 2 * n * (2 * n - 1) ** 4 and M * M >= 8 * n * (2 * n - 1) ** 2,
            'P2old': M * M >= 32 * n * (2 * n - 1) ** 2, 'HS3old': M ** 3 >= 32 * n * (2 * n - 1) ** 4,
            'K4': 71 * M >= 20 * (2 * n - 1) * (n + 15)}
def closed(c):
    import math
    return {'S1': math.ceil(8 / c ** 2), 'Ch': math.ceil(32 / c ** 3), 'HSL': max(math.ceil(32 / c ** 3), math.ceil(32 / c ** 2)),
            'P2old': math.ceil(128 / c ** 2), 'HS3old': math.ceil(512 / c ** 3), 'K4': math.ceil(600 / (71 * c - 40))}
if __name__ == '__main__':
    N = int(sys.argv[1]) if len(sys.argv) > 1 else 20000
    for cs in ('7/10', '2/3'):
        c = F(cs); last = {}
        for n in range(2, N + 1):
            for k, v in conds(c, n).items():
                if not v: last[k] = n
        cl = closed(c)
        print('c=%s: least n0 with the condition for all n in [n0, %d] (exact scan) / closed-form sufficient bound: %s' % (
            cs, N, ', '.join('%s %d / %d' % (k, last.get(k, 1) + 1, cl[k]) for k in cl)))
