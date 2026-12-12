# band050 pilot sample from work050.tsv (stratified; modelled on band055/sample055.py).  Writes "n M mask" lines sorted
# by (n, M).  Strata: every 10th n from 15 (first and last listed M + 2 random; 4 random for n >= 400), every 3rd n of
# the top 30 listed n (+2 random), 15 points with M = Mlo = ceil(n^2/2) (incl. the largest such n), 15 random points with
# M = Mhi = ceil(0.55 n^2) - 1, 5 random points of each mask value other than 32 that occurs, 20 random mask-32 points
# with n >= 400, 12 random listed M at the largest n, and 40 uniform random lines of the whole list.
# usage: sample050.py work050.tsv [seed] > sample.tsv
import sys, random
path = sys.argv[1]; seed = int(sys.argv[2]) if len(sys.argv) > 2 else 50
L = [tuple(map(int, l.split())) for l in open(path)]
by = {}
for x in L: by.setdefault(x[0], []).append(x)
rnd = random.Random(seed); S = set(); ns = sorted(by); NHI = ns[-1]
def mlo(n): return -((-n * n) // 2)
def mhi(n): return -((-11 * n * n) // 20) - 1
for n in list(range(15, NHI + 1, 10)) + ns[-30::3] + [NHI]:
    if n not in by: continue
    r = by[n]; S.add(r[0]); S.add(r[-1])
    for x in rnd.sample(r, min(4 if n >= 400 else 2, len(r))): S.add(x)
lo = [by[n][0] for n in ns if by[n][0][1] == mlo(n)]
for x in [lo[-1]] + rnd.sample(lo, min(14, len(lo))): S.add(x)
hi = [by[n][-1] for n in ns if by[n][-1][1] == mhi(n)]
for x in rnd.sample(hi, min(15, len(hi))): S.add(x)
for mk in sorted({x[2] for x in L}):
    if mk == 32: continue
    pool = [x for x in L if x[2] == mk]
    for x in rnd.sample(pool, min(5, len(pool))): S.add(x)
m32 = [x for x in L if x[2] == 32 and x[0] >= 400]
for x in rnd.sample(m32, min(20, len(m32))): S.add(x)
top = by[NHI]
for x in rnd.sample(top, min(12, len(top))): S.add(x)
for x in rnd.sample(L, 40): S.add(x)
for x in sorted(S): print('%d\t%d\t%d' % x)
print('sample %d points over %d n; largest n %d; M = Mlo: %d; M = Mhi: %d; masks %s' % (len(S), len({x[0] for x in S}), NHI,
      sum(1 for x in S if x[1] == mlo(x[0])), sum(1 for x in S if x[1] == mhi(x[0])),
      sorted({x[2] for x in S})), file=sys.stderr)
