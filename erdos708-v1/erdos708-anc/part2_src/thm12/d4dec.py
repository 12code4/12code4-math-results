# hall15: second checker for the D4 rows, 60-digit Decimal, written separately from dm.py (no directed rounding;
# plain real-form evaluation as in Theorem 11's new11.py convention).  usage: d4dec.py c n0 Tstar
import sys
from decimal import Decimal as D, getcontext
from fractions import Fraction as F
getcontext().prec = 60
def dd(x): x = F(x); return D(x.numerator) / D(x.denominator)
def ok(n, c, T):
    n = D(n); c = dd(c); T = dd(T); M = c * n * n
    k1 = n + 1; k0 = M / (2 * n - 1); Lm = 4 * (M / (2 * n - 1) - 1); tau = M / (2 * n)
    sg = (M / k1).sqrt(); w = ((1 + 1 / sg) / M) ** (D(1) / D(3))
    j8 = 1 / T + 4 / (T * T) + k1 * w * w + 7 * w / T + 12 / (T * T * k0) + (k1 / (2 * n)) * (1 + 1 / sg + 4 / (T * k0)) ** 2
    if not j8 < 1: return False
    Y = (T * k1 - Lm) * (1 + 1 / sg)
    if Y <= 0: return False
    th = tau * (Y - tau) / (2 * M) if Y >= 2 * tau else Y * Y / (8 * M)
    if th >= 1: return False
    return 8 * (Y / sg.sqrt() + Y.sqrt()) <= (1 - th) * D(8) / D(35) * M.sqrt()
c = F(sys.argv[1]); n0 = int(sys.argv[2]); Ts = F(sys.argv[3])
grid = [F(300 + i, 100) for i in range(301)]
print('d4dec c', c, 'n0', n0, '| pass at n0, T*:', ok(n0, c, Ts), '| n0-1 fails for all grid T:', not any(ok(n0 - 1, c, T) for T in grid), flush=True)
