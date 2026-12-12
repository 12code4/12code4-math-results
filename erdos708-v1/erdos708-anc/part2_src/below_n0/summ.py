# summarise map19 output: per type, the n for which the type closes every M in [ceil(c n^2), Mup)
import sys
from fractions import Fraction as F
fn = sys.argv[1]; c = F(sys.argv[2])
keys = ['X6','XV6','D1','D2c','D2n5','CNT','S1','Ch','P2','l01']
rows = []
for line in open(fn):
    if line.startswith('#'): continue
    p = line.rstrip('\n').split('\t')
    n, Mlo0, Mup = int(p[0]), int(p[1]), int(p[2])
    if len(p) < 8: continue
    th = dict(zip(keys, map(int, p[7].split())))
    Mlo = -((-c.numerator*n*n)//c.denominator)
    rows.append((n, Mlo, Mup, th))
for k in keys:
    bad = [n for n, Mlo, Mup, th in rows if Mlo < Mup and th[k] > Mlo]
    print('%-5s fails somewhere in [c n^2, Mup) for %d values of n; largest such n = %s; smallest n from which it never fails = %s'
          % (k, len(bad), max(bad) if bad else '-', (max(bad) + 1) if bad else min(r[0] for r in rows)))
tot = 0; last = None; per = []
for n, Mlo, Mup, th in rows:
    close = max(th[k] for k in ['X6','XV6','D1','D2c','D2n5','CNT'])
    o = max(0, min(close, Mup) - Mlo); tot += o
    if o: last = n
print('open (n, M) pairs for c=%s: %d; last n with an open M: %s' % (c, tot, last))
