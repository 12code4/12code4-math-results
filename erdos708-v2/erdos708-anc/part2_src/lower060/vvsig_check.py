# lower060: independent check of vvsig_cert.py (no shared code).  A connected 3-vertex graph has a spanning path, so every
# connected S-tight 3-shape is {v*r1, v, v*r2} (normalised) with r1, r2 tight ratios p/q (p, q >= 2 coprime, p != q,
# p + q < S, either orientation).  Builds that set directly, compares it with the generator's file, and recomputes sigma,
# R (by the pair identity 2(y_i + y_j)/s_ij, y = 1/w) and R2 (inclusion-exclusion with the triple term) for every shape.
# usage: vvsig_check.py shapes3_S50.txt
import sys
from fractions import Fraction as Fr
from math import gcd
S = 50
rat = [Fr(p, q) for p in range(2, S) for q in range(2, S) if p != q and p + q < S and gcd(p, q) == 1]
def prim(xs):
    L = 1
    for x in xs: L = L * x.denominator // gcd(L, x.denominator)
    ints = [int(x * L) for x in xs]; g = 0
    for i in ints: g = gcd(g, i)
    return tuple(sorted(i // g for i in ints))
mine = set()
for r1 in rat:
    for r2 in rat:
        W = prim([r1, Fr(1), r2])
        if len(set(W)) == 3 and all(W[j] % W[i] for i in range(3) for j in range(i + 1, 3)): mine.add(W)
theirs = {}; bad = 0
for line in open(sys.argv[1]):
    if line.startswith('#'): continue
    a, b, c, s, R, R2 = line.split(); W = (int(a), int(b), int(c)); theirs[W] = (Fr(s), Fr(R), Fr(R2))
print('spanning-path construction: %d shapes; generator file: %d shapes; identical sets: %s' % (len(mine), len(theirs), mine == set(theirs)))
mx = {Fr(29, 8): 0, Fr(19, 4): 0, Fr(31, 6): 0, None: 0}; mx2 = 0
for W in mine:
    y = [Fr(1, w) for w in W]; D = sum(y)
    sig = D / min(y)
    Rv = 0; pairs = 0
    for i in range(3):
        for j in range(i + 1, 3):
            g = gcd(W[i], W[j]); sij = (W[i] + W[j]) // g
            Rv += 2 * (y[i] + y[j]) / sij                      # = 2/lcm (pair identity)
            pairs += Fr(g, W[i] * W[j])                         # 1/lcm
    Rv /= D
    l = W[0] * W[1] // gcd(W[0], W[1]); l = l * W[2] // gcd(l, W[2])
    R2 = (pairs - Fr(1, l)) / D
    if W in theirs and theirs[W] != (sig, Rv, R2): bad += 1
    for lim in mx:
        if lim is None or sig < lim: mx[lim] = max(mx[lim], Rv)
    mx2 = max(mx2, R2)
print('value mismatches against the file: %d' % bad)
exp = {Fr(29, 8): Fr(11, 25), Fr(19, 4): Fr(16, 29), Fr(31, 6): Fr(12, 19), None: Fr(20, 31)}
for lim in mx: print('  max R, sigma < %s: %s (lemma value %s) %s' % (lim, mx[lim], exp[lim], 'OK' if mx[lim] <= exp[lim] else 'FAIL'))
print('  max R2: %s (lemma value 9/31) %s' % (mx2, 'OK' if mx2 <= Fr(9, 31) else 'FAIL'))
nc = max(Fr(4, S), Fr(2, 5) + Fr(2, S))
print('  non-connected (component bound): R <= %s <= 11/25: %s; R2 <= R/2 <= %s <= 9/31: %s' % (nc, nc <= Fr(11, 25), nc / 2, nc / 2 <= Fr(9, 31)))
ok = mine == set(theirs) and bad == 0 and all(mx[l] <= exp[l] for l in mx) and mx2 <= Fr(9, 31) and nc <= Fr(11, 25)
print('ALL CHECKS PASS' if ok else 'CHECK FAILED')
