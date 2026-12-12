"""half: checker B for (H1)/(H2) (see hs3g.py), independent code path: G* via hs4cert_b.gstar_b (Fractions for
lambda and tau, trial-division primality, sqrt-loop divisors; imported read-only), v enumerated from tau as a
Fraction, multiples j v enumerated by x = v*j for j = 4, 6, ... .  usage: hs3g_b.py c n_lo n_hi"""
import sys
sys.dont_write_bytecode = True
sys.path.insert(0, '/path/to/erdos-708/src/hall_dec3/hs4')
from fractions import Fraction
from hs4cert_b import gstar_b

def ok(n, c):
    M = c * n * n; M = M.numerator // M.denominator + (1 if M.denominator != 1 else 0)
    tau = Fraction(M, 2 * n)
    h1 = M >= 4 * n - 2; h2 = h1 and M >= 12 * n - 6
    v = int(tau) + 1
    while v <= 2 * n - 1 and (h1 or h2):
        assert v > tau
        if gstar_b(v, n, M) or gstar_b(2 * v, n, M): h1 = h2 = False
        if h2:
            good = 0
            for x in range(4 * v, M + 1, 2 * v):
                if not gstar_b(x, n, M): good += 1
                if good == 2: break
            if good < 2: h2 = False
        v += 1
    return h1, h2

if __name__ == '__main__':
    c = Fraction(sys.argv[1]); lo, hi = int(sys.argv[2]), int(sys.argv[3])
    f1, f2 = [], []
    for n in range(lo, hi + 1):
        h1, h2 = ok(n, c)
        if not h1: f1.append(n)
        if not h2: f2.append(n)
    print('HS checker B  c=%s  n in [%d, %d]:  (H1) fails at %d n, last %s;  (H2) fails at %d n, last %s'
          % (c, lo, hi, len(f1), f1[-1] if f1 else None, len(f2), f2[-1] if f2 else None))
    print('  (H1) failing n: %s' % f1)
    print('  (H2) failing n: %s' % f2)
