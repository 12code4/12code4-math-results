"""half: checker A for the Hall-small hypotheses (H1) and (H2) with D_A <= 3 (note notes/half-claude-2026-12-04.md, section 4).

At M0 = ceil(c n^2), tau = M0/(2n):
  (H1)  4n - 2 <= M0, and for every integer v with tau < v <= 2n - 1:  v not in G*(M0) and 2v not in G*(M0).
  (H2)  (H1), 6(2n - 1) <= M0, and for every integer v with tau < v <= 2n - 1 there are at least two even j >= 4
        with j v <= M0 and j v not in G*(M0).
(H1) => Hall for small values alone for m' = 2, 3 with D_A <= 3 (Lemma HS3G);  (H2) => also m' = 4 (Lemma HS4G3).
G*(M) is hs4cert.in_gstar (imported read-only from src/hall_dec3/hs4).  Exact integers.
Closed forms [proved]: (H1) for n >= ceil(64/c^3) (Lemma HS4E), (H2) for n >= ceil(576/c^3) (Lemma E(2) for 4v, 6v).
usage: hs3g.py c n_lo n_hi
"""
import sys
sys.dont_write_bytecode = True
sys.path.insert(0, '/path/to/erdos-708/src/hall_dec3/hs4')
from fractions import Fraction
from hs4cert import spf_table, in_gstar

def check(n, c, spf):
    M = -((-c.numerator * n * n) // c.denominator)
    h1 = 4 * n - 2 <= M; h2 = h1 and 6 * (2 * n - 1) <= M; why1 = why2 = None
    for v in range(M // (2 * n) + 1, 2 * n):
        if h1 and (in_gstar(v, n, M, spf) or in_gstar(2 * v, n, M, spf)):
            h1 = h2 = False; why1 = v
        if h2:
            cnt = 0; j = 4
            while j * v <= M and cnt < 2:
                if not in_gstar(j * v, n, M, spf): cnt += 1
                j += 2
            if cnt < 2: h2 = False; why2 = v
        if not h1 and not h2: break
    return M, h1, h2, why1, why2

if __name__ == '__main__':
    c = Fraction(sys.argv[1]); lo, hi = int(sys.argv[2]), int(sys.argv[3])
    spf = spf_table(-((-c.numerator * hi * hi) // c.denominator) + 10)
    f1, f2 = [], []
    for n in range(lo, hi + 1):
        M, h1, h2, w1, w2 = check(n, c, spf)
        if not h1: f1.append((n, w1))
        if not h2: f2.append((n, w2))
    print('HS checker A  c=%s  n in [%d, %d]:  (H1) fails at %d n, last %s;  (H2) fails at %d n, last %s'
          % (c, lo, hi, len(f1), f1[-1] if f1 else None, len(f2), f2[-1] if f2 else None))
    print('  (H1) failing n: %s' % [x[0] for x in f1])
    print('  (H2) failing n: %s' % [x[0] for x in f2])
    print('  closed forms: (H1) every n >= %d, (H2) every n >= %d'
          % (-((-64 * c.denominator ** 3) // c.numerator ** 3), -((-576 * c.denominator ** 3) // c.numerator ** 3)))
