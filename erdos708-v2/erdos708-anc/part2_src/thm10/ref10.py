# hall13 second checker (written from notes §3-§4, not from new10.py): exact rationals with directed rounding.
# For config X in {D2n, D2c, D1, D1b}, n, c, T it returns True (certified pass), False (certified fail) or None.
# usage: ref10.py c config n T [n2 ...]      e.g.  ref10.py 9/10 D2n 96743 53/20
import sys, math
from fractions import Fraction as F
P = 10 ** 45
def sq(x, up):   # rational bound of sqrt(x), x >= 0 Fraction; |error| <= 1/P
    a = math.isqrt(x.numerator * P * P // x.denominator)
    return F(a + (1 if up else 0), P)
def cb(x, up):   # rational bound of cube root of x
    N = x.numerator * P ** 3 // x.denominator
    lo, hi = 0, 1
    while hi ** 3 <= N: hi *= 2
    while hi - lo > 1:
        mid = (lo + hi) // 2
        if mid ** 3 <= N: lo = mid
        else: hi = mid
    return F(lo + (1 if up else 0), P)
def cert(c, X, n, T):
    res = []
    for up in (True, False):          # up=True: every rounding against the inequality (certify pass); False: in favour
        M = c * n * n; tau = M / (2 * n)
        if X == 'D2n': kx, nmod, de, two = n + 3, 2, F(1, 3), True;  L = 2 * (M / (2 * n - 1) - 1); km = M / (2 * n - 1)
        if X == 'D2c': kx, nmod, de, two = n + 3, 1, F(1, 2), False; L = 2 * M / (2 * n - 1) - 1;  km = 2 * M / (2 * n - 1)
        if X == 'D1':  kx, nmod, de, two = n + 1, 1, F(1, 2), False; L = sq(M, not up) - 1;         km = sq(M, not up)
        if X == 'D1b': kx, nmod, de, two = n, 1, F(1, 2), False;     L = M / (2 * n - 1) - 1;      km = M / (2 * n - 1)
        s = sq(M / kx, not up)                     # sigma lower bound when certifying a pass
        w = cb((1 + 1 / s) / M, up)
        # Case 1: sum of the terms of (J6)/(J5') must be < 1
        if two:
            S1 = 1 / T + F(2, 3) / T ** 2 + kx * w * w + 3 * w / T + 2 / (T * T * km) + F(kx, 2 * n) * (1 + 1 / s + 2 / (T * km)) ** 2
        else:
            S1 = 1 / T + kx * w * w + w / T + F(kx, 2 * n) * (1 + 1 / s + 1 / (T * km)) ** 2
        c1 = S1 < 1
        # Case 2
        Y = (T * kx - L) * (1 + 1 / s)
        if Y <= 0: c2 = True
        else:
            Psi = tau * (Y - tau) if Y >= 2 * tau else Y * Y / 4
            th = Psi / (2 * M)
            a = 2 if nmod == 2 else 1
            lhs = a * (Y / sq(s, not up) + sq(Y, up))
            rhs = (1 - th) * de * sq(M, not up)
            c2 = th < 1 and lhs <= rhs
        res.append(c1 and c2)
    if res[0]: return True
    if not res[1]: return False
    return None
if __name__ == "__main__":
    c = F(sys.argv[1]); X = sys.argv[2]; T = F(sys.argv[4])
    for n in [int(x) for x in sys.argv[3].split(',')]:
        print(X, 'c', c, 'n', n, 'T', T, '->', cert(c, X, n, T))
