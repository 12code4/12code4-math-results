# Compare own masks (from own thresholds) with the y-lists. usage: cmp.py band thr_mine.tsv ylist base nmax
import sys, subprocess, hashlib, os
from fractions import Fraction as F
HERE = os.path.dirname(os.path.abspath(__file__))
BANDS = {'065': (F(13, 20), F(2, 3)), '060': (F(3, 5), F(13, 20))}
BITS = [1, 2, 4, 8, 16, 32]
b, thrf, yf, basef, nmax = sys.argv[1], sys.argv[2], sys.argv[3], sys.argv[4], int(sys.argv[5])
clo, chi = BANDS[b]
def ceilF(x): return -((-x.numerator) // x.denominator)

def load(f):
    d = {}
    for line in open(f):
        n, M, m = map(int, line.split())
        assert (n, M) not in d
        d[(n, M)] = m
    return d
sha = lambda f: hashlib.sha256(open(f, 'rb').read()).hexdigest()
print('sha256', os.path.basename(yf), sha(yf)); print('sha256', os.path.basename(basef), sha(basef))
Y = load(yf); B = load(basef)
# y-list is a line-by-line subset of the base list with contained masks
notin = [k for k in Y if k not in B]; notcont = [k for k in Y if k in B and (Y[k] & ~B[k])]
yorder = [tuple(map(int, l.split()[:2])) for l in open(yf)]; border = [tuple(map(int, l.split()[:2])) for l in open(basef)]
pos = {k: i for i, k in enumerate(border)}
mono = all(pos[yorder[i]] < pos[yorder[i + 1]] for i in range(len(yorder) - 1)) if not notin else False
print('y-list lines %d, base lines %d; y not in base: %d; y mask not contained: %d; y order is a subsequence of base: %s'
      % (len(Y), len(B), len(notin), len(notcont), mono))
bad_band = [k for k in Y if not (clo * k[0] ** 2 <= k[1] < chi * k[0] ** 2) or not (0 < Y[k] < 64)]
print('y-list points outside the exact band or with mask outside 1..63:', len(bad_band))

thr = {}
for line in open(thrf):
    p = line.rstrip('\n').split('\t')
    n, Mlo, Mhi = int(p[0]), int(p[1]), int(p[2]); thr[n] = (Mlo, Mhi, list(map(int, p[3].split())))
nfeas = nown = nmiss = nextra_pts = nextra_bits = 0; miss = []; perbit_miss = [0] * 6
listed_nonfeas = 0; ylist_n = sorted(set(k[0] for k in Y))
for n in range(15, nmax + 1):
    Mlo, Mhi, t = thr[n]
    assert Mlo == ceilF(clo * n * n) and Mhi == ceilF(chi * n * n) - 1
    out = subprocess.run([HERE + '/../bin/feas', str(n), str(Mlo), str(Mhi + 1)], capture_output=True, text=True).stdout.split()
    feas = [int(out[i + 1]) for i in range(0, len(out), 2)]
    fs = set(feas); nfeas += len(feas)
    for M in feas:
        own = sum(BITS[i] for i in range(6) if M < t[i])
        lm = Y.get((n, M), 0)
        if own: nown += 1
        if own & ~lm:
            nmiss += 1; miss.append((n, M, own, lm))
            for i in range(6):
                if own & ~lm & BITS[i]: perbit_miss[i] += 1
        if lm and not own: nextra_pts += 1
        if lm & ~own: nextra_bits += 1
    listed_nonfeas += sum(1 for (nn, M) in Y if nn == n and M not in fs)
beyond = sum(1 for k in Y if k[0] > nmax or k[0] < 15)
print('band %s, n = 15..%d: feasible %d, own-open %d, MISSING %d (per bit X6,XV,D1,D2c,D2n,CNT: %s), '
      'extra points (listed, own mask 0) %d, listed points with a bit not in own mask %d, listed but not GS-feasible %d, '
      'listed with n outside [15, %d] %d' % (b, nmax, nfeas, nown, nmiss, perbit_miss, nextra_pts, nextra_bits,
                                            listed_nonfeas, nmax, beyond))
for m in miss[:20]: print('  missing', m)
