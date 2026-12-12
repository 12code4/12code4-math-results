# Fresh referee: sample of work060y points for the own re-certification (fcheck.c).
# usage: python3 sample.py WORKLIST RUNDIR OUT   (seed 6002, fixed)
import sys, glob, random, collections
wl, rd, out = sys.argv[1:4]
L = [tuple(map(int, l.split())) for l in open(wl)]
rng = random.Random(6002)
pick = collections.OrderedDict()
def add(p, why):
    if p not in pick: pick[p] = why
for p in rng.sample(L, 300): add(p, 'uniform')
rows = []
for f in glob.glob(rd + '/n*_o?.txt'):
    for line in open(f):
        t = line.split('\t'); kv = dict(x.split('=') for x in t[3].split())
        rows.append((float(t[4]), int(kv['nodes']), (int(t[0]), int(t[1]), int(t[2]))))
for r in sorted(rows, reverse=True)[:15]: add(r[2], 'slowest')
for r in sorted(rows, key=lambda r: -r[1] / r[2][0] ** 2)[:10]: add(r[2], 'max nodes/n^2')
by = collections.defaultdict(list)
for p in L: by[p[2]].append(p)
for m in sorted(by):
    for p in rng.sample(by[m], min(5, len(by[m]))): add(p, 'mask %d' % m)
byn = collections.defaultdict(list)
for p in L: byn[p[0]].append(p)
for nn in [15, 16, 50, 103, 104, 105, 153, 154, 200, 239, 240, 241, 265, 288, 289] + rng.sample(sorted(byn), 15):
    ps = sorted(byn[nn], key=lambda p: p[1]); add(ps[0], 'band edge low n=%d' % nn); add(ps[-1], 'band edge high n=%d' % nn)
with open(out, 'w') as f:
    for p, why in pick.items(): f.write('%d\t%d\t%d\t%s\n' % (p + (why,)))
print(len(pick), 'points;', collections.Counter(w.split(' n=')[0] for w in pick.values()))
