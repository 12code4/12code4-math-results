# pilot067 sample from work067.tsv (seed 67); writes n M mask lines sorted by (n, M)
import sys, random
L = [tuple(map(int, l.split())) for l in open(sys.argv[1])]
by = {}
for n, M, m in L: by.setdefault(n, []).append((n, M, m))
rnd = random.Random(67); S = set()
ns = sorted(by)
def ceil23(n): return -((-2 * n * n) // 3)
for n in list(range(15, 356, 10)) + list(range(340, 356, 3)) + [355]:
    if n not in by: continue
    r = by[n]; S.add(r[0]); S.add(r[-1])
    for x in rnd.sample(r, min(2 if n < 300 else 4, len(r))): S.add(x)
lo = [by[n][0] for n in ns if by[n][0][1] == ceil23(n)]           # M = ceil(2n^2/3) listed
print('n with M=ceil(2n^2/3) listed:', len(lo), 'largest', lo[-1][:2], file=sys.stderr)
for x in [lo[-1]] + rnd.sample(lo, 12): S.add(x)
for x in rnd.sample([x for x in L if x[2] == 63], 5): S.add(x)
for x in rnd.sample([x for x in L if x[2] == 32 and x[0] >= 330], 10): S.add(x)
for x in sorted(S): print('%d\t%d\t%d' % x)
print('sample', len(S), 'points over', len({x[0] for x in S}), 'n', file=sys.stderr)
