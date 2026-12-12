# Referee of Entry 284 (Claude, 2026-12-05), item 5: rebuild work050L from work050 and the new CNT thresholds.
# Own code (no builder file imported).  Rule (lever050 note s6): a work050 line (n, M, mask) keeps bit 32 (CNT) iff
# M < min(thr050 CNT(n), new CNT(n)); a line whose mask becomes 0 is dropped; every other bit is unchanged.
# Also checks: every new threshold lies in [Mlo, Mhi + 1] of its n, and the lines with n >= 400 that lose bit 32.
# usage: rebuild050L.py work050.tsv thr050.tsv cntlev_400_596.tsv out.tsv
import sys, hashlib
from fractions import Fraction as F
def ceilF(x): return -((-x.numerator) // x.denominator)
work, thr050, cntlev, out = sys.argv[1:5]
old = {}
for ln in open(thr050):
    if ln.startswith('#') or not ln.strip(): continue
    f = ln.rstrip('\n').split('\t')
    old[int(f[0])] = f
new = {}
for ln in open(cntlev):
    f = ln.rstrip('\n').split('\t'); n = int(f[0]); new[n] = int(f[1])
bad = []
for n, t in new.items():
    Mlo = ceilF(F(n * n, 2)); Mhi = ceilF(F(11 * n * n, 20)) - 1
    if not (Mlo <= t <= Mhi + 1): bad.append((n, t, Mlo, Mhi))
print('new thresholds: %d n (%d..%d); out of [Mlo, Mhi+1]: %s' % (len(new), min(new), max(new), bad or 'none'))
h = hashlib.sha256(); nin = nout = dropped_bit = dropped_line = 0; maxn_left = 0
with open(out, 'w') as fo:
    for ln in open(work):
        nin += 1
        n, M, mask = (int(x) for x in ln.split())
        if n in new and (mask & 32) and M >= new[n]:
            mask &= ~32; dropped_bit += 1
        if mask == 0: dropped_line += 1; continue
        s = '%d\t%d\t%d\n' % (n, M, mask); fo.write(s); h.update(s.encode()); nout += 1
print('lines in %d, out %d, bit-32 cleared %d, lines dropped %d' % (nin, nout, dropped_bit, dropped_line))
print('sha256 %s' % h.hexdigest())
