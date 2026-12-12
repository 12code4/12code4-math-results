# aggregate C outputs: coverage, non-certified list, counts by result, node counts, per-n hash files
import sys, glob, collections, hashlib
files = sys.argv[1:]
rows = []
for fn in files:
    for l in open(fn):
        p = l.rstrip('\n').split('\t')
        if len(p) < 5: continue
        f = dict(x.split('=') for x in p[3].split())
        rows.append((int(p[0]), int(p[1]), int(p[2]), f, float(p[4]), p[5] if len(p) > 5 else ''))
rows.sort()
tot = collections.Counter(); bad = []
nodemax = collections.defaultdict(int); tsum = 0.0
for n, M, mask, f, t, fl in rows:
    for k in 'SFCX': tot[k] += int(f[k])
    if int(f['X']) > 0: bad.append((n, M, mask, fl))
    nodemax[n] = max(nodemax[n], int(f['nodes'])); tsum += t
ns = sorted(set(r[0] for r in rows))
print('points', len(rows), 'n from', ns[0], 'to', ns[-1], 'distinct n', len(ns))
print('results', dict(tot), 'non-certified (n,M):', len(bad))
for b in bad[:20]: print('  NOT CERTIFIED', b)
print('sum of per-point times %.0f s' % tsum)
for n in [30, 60, 100, 150, 200, 250, 300, 350, 400, 414]:
    if n in nodemax: print('  max B&B nodes at n=%d: %d (= %.2f n^2)' % (n, nodemax[n], nodemax[n] / n / n))
