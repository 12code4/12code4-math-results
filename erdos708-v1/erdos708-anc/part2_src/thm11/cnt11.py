# hall14: counting conditions of Theorem 11 at M = ceil(c n^2) (all conditions increasing in M), exact integers/Fractions.
# Reuses hall13's m3gen.py (imported read-only) for S1/Ch/P2, Lemma I_A (m >= m1) and the l >= 2 options;
# replaces the l <= 1 branch (Triple'', needs 21c > 16) by:
#   ratio : 3M >= 2n(n+1)                         (all values in (M/k, 3M/k), so V \ V_min ⊆ 2 V_min)
#   Quad  : 121 M >= 80 n^2 + 1072 n               (|V_min| >= 4: Quadruple Lemma, union > (121/80)M/n - 67/5 >= n)
#   HS2   : M^3 >= 8 n (2n-1)^4                    (Hall for small values alone, |V_min| = 2, D <= 1, loss E_2 = 1)
#   HS3   : M^3 >= 32 n (2n-1)^4                   (|V_min| = 3, loss E_3 = 3)
# usage: cnt11.py c Aall lo hi [step]
import sys, math, os
from fractions import Fraction as F
sys.dont_write_bytecode = True
sys.path.insert(0, '../thm10')
import m3gen
def cheap11(n, c, Aall):
    d, M, m1 = m3gen.cheap(n, c, Aall)
    del d['m3_l01']
    d['ratio'] = 3 * M >= 2 * n * (n + 1)
    d['Quad'] = 121 * M >= 80 * n * n + 1072 * n
    d['HS2'] = M ** 3 >= 8 * n * (2 * n - 1) ** 4
    d['HS3'] = M ** 3 >= 32 * n * (2 * n - 1) ** 4
    return d, M, m1
def allok(n, c, Aall):
    d, M, m1 = cheap11(n, c, Aall)
    if not all(d.values()): return False, d, None
    r = m3gen.m3(n, c, Aall)
    return r is None, d, r
if __name__ == "__main__":
    c = F(sys.argv[1]); Aall = int(sys.argv[2]); lo, hi = int(sys.argv[3]), int(sys.argv[4])
    step = int(sys.argv[5]) if len(sys.argv) > 5 else 1
    B, m1 = m3gen.setup(c, Aall); Dm = (m1 - 1) * m1 // 2
    a = 2 * c - 1; nt = max(1, math.ceil((2 * Dm + 1) / (2 * a)))
    while a * nt * nt - (2 * Dm + 1) * nt - (Dm - 1) * (Dm + 2) < 0: nt += 1
    # first n from which the cheap (polynomial) conditions hold, scanned on [1, hi]
    lastc = None
    for n in range(2, hi + 1):
        d, M, _ = cheap11(n, c, Aall)
        if not all(d.values()): lastc = n
    last = None; first = None
    for n in range(lo, hi + 1, step):
        good, d, r = allok(n, c, Aall)
        if good and first is None: first = n
        if not good: last = n; first = None
    print('c', c, 'Aall', Aall, 'B', B, 'm1', m1, 'Dmax', Dm, '| cheap conds last fail', lastc,
          '| scan', lo, hi, 'step', step, 'all ok from', first, 'last fail', last, '| pair-option tail from', nt, flush=True)
    if last is not None:
        good, d, r = allok(last, c, Aall); print('  at', last, 'failing', [x for x, v in d.items() if not v], 'm3', r)
