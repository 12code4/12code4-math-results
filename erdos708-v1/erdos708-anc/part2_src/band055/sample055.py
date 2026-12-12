# pilot055 sample from work055.tsv (modelled on below_n0/pilot060/sample060.py); writes n M mask lines sorted by (n, M).
# Every 10th n from 15 (first and last listed M + 2 random, 4 for n >= nhi - 60), every 3rd n in the top 16 values of n,
# 13 points with M = Mlo = ceil(0.55 n^2) listed (including the largest such n), 5 random mask-63 points, 10 random
# mask-32 points from the top 30 values of n, and up to 14 random listed M at the largest n.
# usage: sample055.py work055.tsv > sample.tsv
import sys, random
path = sys.argv[1]
L = [tuple(map(int, l.split())) for l in open(path)]
by = {}
for n, M, m in L: by.setdefault(n, []).append((n, M, m))
rnd = random.Random(55); S = set(); ns = sorted(by); NHI = ns[-1]
def mlo(n): return -((-11 * n * n) // 20)
for n in list(range(15, NHI + 1, 10)) + list(range(NHI - 15, NHI + 1, 3)) + [NHI]:
    if n not in by: continue
    r = by[n]; S.add(r[0]); S.add(r[-1])
    for x in rnd.sample(r, min(2 if n < NHI - 60 else 4, len(r))): S.add(x)
lo = [by[n][0] for n in ns if by[n][0][1] == mlo(n)]
print('n with M = Mlo listed: %d, largest %s' % (len(lo), lo[-1][:2]), file=sys.stderr)
for x in [lo[-1]] + rnd.sample(lo, 12): S.add(x)
m63 = [x for x in L if x[2] == 63]
for x in rnd.sample(m63, min(5, len(m63))): S.add(x)
m32 = [x for x in L if x[2] == 32 and x[0] >= NHI - 30]
for x in rnd.sample(m32, min(10, len(m32))): S.add(x)
top = by[ns[-1]]
for x in rnd.sample(top, min(14, len(top))): S.add(x)
for x in sorted(S): print('%d\t%d\t%d' % x)
print('sample %d points over %d n; largest n %d; points with M = Mlo: %d' % (len(S), len({x[0] for x in S}), ns[-1],
      sum(1 for x in S if x[1] == mlo(x[0]))), file=sys.stderr)
