# Fresh referee: band membership and hand-over arithmetic for the c = 0.6 band (exact integers).
#  (a) every work060y line has 5M >= 3n^2 and 20M < 13n^2, 15 <= n <= 289; every work065y line 20M >= 13n^2, 3M < 2n^2;
#  (b) [the two bands meet at 20M = 13n^2 by definition (strict / non-strict); nothing to compute]
#  (c) polynomial conjuncts of the CNT row (Lemma D3 split, HSL, Ch, K4, K5) and S1 at M = ceil(0.6 n^2) for every
#      n in [290, NMAX] (all are increasing in M, so they hold on the whole band).
import sys
w60, w65 = sys.argv[1], sys.argv[2]; NMAX = int(sys.argv[3]) if len(sys.argv) > 3 else 200000
def cdiv(a, b): return -(-a // b)
bad = 0
for line in open(w60):
    n, M, m = map(int, line.split())
    if not (5 * M >= 3 * n * n and 20 * M < 13 * n * n and 15 <= n <= 289 and 0 < m < 64): bad += 1
print('work060y lines outside the band or bad mask:', bad)
bad = 0; mx = 0
for line in open(w65):
    n, M, m = map(int, line.split()); mx = max(mx, n)
    if not (20 * M >= 13 * n * n and 3 * M < 2 * n * n): bad += 1
print('work065y lines outside its band:', bad, ' max n', mx)
S1 = lambda n, M: M * M >= 2 * n * (2 * n - 1) ** 2
Ch = lambda n, M: M ** 3 >= (2 * n) ** 3 * (2 * n - 1) ** 2
HSL = lambda n, M: M ** 3 >= 2 * n * (2 * n - 1) ** 4 and M * M >= 8 * n * (2 * n - 1) ** 2
K4 = lambda n, M: 71 * M >= 20 * (2 * n - 1) * (n + 15)
K5 = lambda n, M: 21 * M >= 5 * (2 * n - 1) * (n + 31)
D3 = lambda n, M: 2 * M >= n * (n + 3)
fails = {k: [] for k in ['S1', 'Ch', 'HSL', 'K4', 'K5', 'D3']}
for n in range(290, NMAX + 1):
    M = cdiv(3 * n * n, 5)
    for k, f in (('S1', S1), ('Ch', Ch), ('HSL', HSL), ('K4', K4), ('K5', K5), ('D3', D3)):
        if not f(n, M) and len(fails[k]) < 5: fails[k].append(n)
print('beyond NMAX each conjunct is a polynomial inequality with positive leading margin at c = 3/5')
print('polynomial conjuncts at M = ceil(0.6 n^2), n in [290, %d]: failures' % NMAX, fails)
# least n from which each holds (scan down from 289)
for k, f in (('S1', S1), ('Ch', Ch), ('HSL', HSL), ('K4', K4), ('K5', K5), ('D3', D3)):
    last = max([n for n in range(15, 290) if not f(n, cdiv(3 * n * n, 5))] or [14])
    print('  %s holds at M = ceil(0.6n^2) for every n in [%d, %d]' % (k, last + 1, NMAX))
