#!/usr/bin/env python3
"""Seeded rerun sample for the run050L referee.  Input: the parsed table written by coverage.py
(n M mask G small big Etot S F C X nodes hash time block o).  Output: pts_cert2g_<i>.tsv (3 shuffled shares,
lines 'n M mask' as the certifier reads them), pts_cert.tsv (small-n subset for the older cert.c), picked.tsv (why).

Sample: the 10 slowest points; 4 random points per block (all 59 blocks, so every worker's blocks); 3 random points
at each n in {201, 202, 203, 299, 300, 301, 414, 415, 416, 494}; all 7 points with n = 495; the max nodes/n^2 point;
3 random points per mask value; 3 random points with the smallest and largest M/n^2 at a few n.
cert.c subset: 50 random points with 201 <= n <= 215 among those picked or added (seeded)."""
import random, sys
rows = [l.rstrip('\n').split('\t') for l in open(sys.argv[1])]
outdir = sys.argv[2]
rng = random.Random(20261206)
P = {}
def add(r, why):
    k = (int(r[0]), int(r[1]), int(r[2]))
    P.setdefault(k, (r, []))[1].append(why)
bytime = sorted(rows, key=lambda r: -float(r[13]))
for r in bytime[:10]: add(r, 'slowest')
byblock = {}
for r in rows: byblock.setdefault(r[14], []).append(r)
for b in sorted(byblock):
    for r in rng.sample(byblock[b], 4): add(r, 'block ' + b)
byn = {}
for r in rows: byn.setdefault(int(r[0]), []).append(r)
for n in (201, 202, 203, 299, 300, 301, 414, 415, 416, 494):
    for r in rng.sample(byn[n], 3): add(r, 'n=%d' % n)
for r in byn[495]: add(r, 'n=495 all')
r = max(rows, key=lambda r: int(r[11]) / int(r[0]) ** 2); add(r, 'max nodes/n^2')
bymask = {}
for r in rows: bymask.setdefault(int(r[2]), []).append(r)
for m in sorted(bymask):
    for r in rng.sample(bymask[m], min(3, len(bymask[m]))): add(r, 'mask %d' % m)
for n in (205, 260, 333, 400, 450, 480):
    L = sorted(byn[n], key=lambda r: int(r[1]))
    add(L[0], 'min M at n=%d' % n); add(L[-1], 'max M at n=%d' % n)
keys = sorted(P)
with open(outdir + '/picked.tsv', 'w') as f:
    for k in keys:
        r, why = P[k]; f.write('\t'.join(r[:3]) + '\t' + r[14] + '\to' + r[15] + '\t' + r[13] + '\t' + '; '.join(why) + '\n')
sh = keys[:]; rng.shuffle(sh)
# balance by recorded time over 3 shares (greedy)
sh.sort(key=lambda k: -float(P[k][0][13]))
shares = [[], [], []]; load = [0.0] * 3
for k in sh:
    i = load.index(min(load)); shares[i].append(k); load[i] += float(P[k][0][13])
for i, s in enumerate(shares):
    rng.shuffle(s)
    with open(outdir + '/pts_cert2g_%d.tsv' % i, 'w') as f:
        for k in s: f.write('%d\t%d\t%d\n' % k)
small = [r for r in rows if 201 <= int(r[0]) <= 215]
cs = rng.sample(small, 50)
with open(outdir + '/pts_cert.tsv', 'w') as f:
    for r in cs: f.write('\t'.join(r[:3]) + '\n')
print('picked', len(keys), 'est cert2g time %.0f s' % sum(load), 'shares', [round(x) for x in load],
      'cert subset', len(cs), 'its cert2g time %.1f s' % sum(float(r[13]) for r in cs))
# second cert.c set (appended): 10 mask-32 points with 231 <= n <= 240 and 5 mask-40 points (231 <= n <= 254)
m32 = [r for r in rows if r[2] == '32' and 231 <= int(r[0]) <= 240]
m40 = [r for r in rows if r[2] == '40']
cs2 = rng.sample(m32, 10) + rng.sample(m40, 5)
with open(outdir + '/pts_cert_b.tsv', 'w') as f:
    for r in cs2: f.write('\t'.join(r[:3]) + '\n')
print('cert set b', len(cs2), 'its cert2g time %.1f s' % sum(float(r[13]) for r in cs2))
