# Referee (2026-12-09): independent enumeration of the bridge cells from the paper's definitions.
# Does not import any lab script. Inputs: thr050.tsv (row thresholds per bit), cntlev_400_596.tsv (Lemma OV lever),
# the batch lists, bridge050_n15_100.tsv.
# GS test: (a) literal W'-packability at (r,2) by trying every factorisation d = x*y (sample of n), and
# (b) a fast test (Omega>=3 and P+<=r, valid for M < (r+1)(r+2), re-derived by the referee) for all n; (a)==(b) checked.
# Mask rule (part2 / rowsG3 r3:work050): bit b set iff M < thr_b(n); CNT bit uses min(thr_CNT, lever) (Prop. r3:mixed).
# Usage: python3 -I enum_ref.py thr050.tsv cntlev.tsv batchdir n15_100.tsv
import sys, gzip, os
thrf, levf, bdir, f15 = sys.argv[1:5]
def ceil_frac(num, den): return -(-num // den)
TH = {}
for l in open(thrf):
    if l.startswith('#'): continue
    f = l.split('\t'); TH[int(f[0])] = [int(x) for x in f[5].split()]
LEV = {int(l.split('\t')[0]): int(l.split('\t')[1]) for l in open(levf)}
N = ceil_frac(11 * 600 * 600, 20) + 5
spf = list(range(N + 1))
for p in range(2, int(N ** .5) + 1):
    if spf[p] == p:
        for q in range(p * p, N + 1, p):
            if spf[q] == q: spf[q] = p
def factor(x):
    fs = []
    while x > 1:
        p = spf[x]; fs.append(p); x //= p
    return fs
def divisors(x):
    ds = [1]
    fs = factor(x); i = 0
    while i < len(fs):
        p = fs[i]; e = 0
        while i < len(fs) and fs[i] == p: e += 1; i += 1
        ds = [d * p ** k for d in ds for k in range(e + 1)]
    return ds
def is_prime(x): return x >= 2 and spf[x] == x
def packable_literal(d, M, r):
    # W'-packable at (r,2): d | product of <=2 pieces; primes free, composites sorted decreasingly need floor(M/q_(i)) >= r+i.
    # Any packing can be reduced to an exact factorisation d = x*y with x|piece1, y|piece2 (gcd reduction keeps conditions).
    for x in divisors(d):
        y = d // x
        if x > y: continue
        comps = sorted([t for t in (x, y) if t > 1 and not is_prime(t)], reverse=True)
        if all(M // q >= r + i + 1 for i, q in enumerate(comps)): return True
    return False
def gs_fast(M, r):
    fs = factor(M); return len(fs) >= 3 and max(fs) <= r
literal_n = {101, 150, 250, 400, 414, 415, 495, 496, 596, 16, 50, 100}
mism = 0; lit = 0
cells = []   # (n, M, mask) infeasible with nonzero mask, 15 <= n <= 596
for n in range(15, 597):
    r = 2 * n - 2
    Mlo = ceil_frac(n * n, 2); Mhi = ceil_frac(11 * n * n, 20) - 1
    th = TH[n]
    cnt_thr = min(th[5], LEV.get(n, 10 ** 18))
    for M in range(Mlo, Mhi + 1):
        feas = gs_fast(M, r)
        if n in literal_n:
            lit += 1
            if feas != (not packable_literal(M, M, r)): mism += 1
        if feas: continue
        mask = 0
        for b in range(5):
            if M < th[b]: mask |= 1 << b
        if M < cnt_thr: mask |= 32
        if mask: cells.append((n, M, mask))
print('literal GS test at %d points (n in %s): mismatches with fast test: %d' % (lit, sorted(literal_n), mism))
mine_101_495 = [c for c in cells if 101 <= c[0] <= 495]
mine_496_596 = [c for c in cells if c[0] >= 496]
mine_15_100 = [c for c in cells if c[0] <= 100]
bl = []
for i in range(71):
    for l in gzip.open(os.path.join(bdir, 'b%03d.tsv.gz' % i), 'rt'):
        a = l.split(); bl.append((int(a[0]), int(a[1]), int(a[2])))
print('my cells n 101..495:', len(mine_101_495), ' batches:', len(bl), ' equal as lists:', mine_101_495 == bl,
      ' equal as sets:', set(mine_101_495) == set(bl), ' distinct batch cells:', len(set(bl)))
print('my cells n 496..596 (must be 0):', len(mine_496_596))
l15 = [tuple(int(x) for x in l.split()) for l in open(f15)]
print('my cells n 15..100:', len(mine_15_100), ' n15_100 list:', len(l15), ' equal:', mine_15_100 == l15)
# spread report
for n in (101, 150, 250, 400, 414, 415, 495):
    a = [c for c in mine_101_495 if c[0] == n]; b = [c for c in bl if c[0] == n]
    print('n=%d mine=%d batch=%d same=%s masks=%s' % (n, len(a), len(b), a == b, sorted(set(c[2] for c in a))))
