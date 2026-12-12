#!/usr/bin/env python3
"""Cell selection of the second checker for the n^2/2 bridge run (list = the 71 staged batches = bridge050_OV).
Boundary cells: per n, the first and last listed M, the first and last listed M of each type bit, and for
n >= 440 the 3 lowest listed M.  Sample: 4 seeded-random listed cells per n.  Plus the lead's 1,078 check cells
(so that both programs have run on them).  Extra (not on the list): n = 496..596 step 4, at M = ceil(n^2/2) and
two seeded-random M of the strip, mask 32 (these cells are closed by rows; a pass here is extra evidence only)."""
import gzip, glob, random, sys, collections
root = sys.argv[1]
cells = collections.defaultdict(list)
for f in sorted(glob.glob(root + '/batches/b*.tsv.gz')):
    for line in gzip.open(f, 'rt'):
        n, M, mask = map(int, line.split()); cells[n].append((M, mask))
tag = collections.defaultdict(set)
rng = random.Random(708050)
for n in sorted(cells):
    L = sorted(cells[n])
    tag[(n,) + L[0]].add('first'); tag[(n,) + L[-1]].add('last')
    for b in (1, 2, 4, 8, 16, 32):
        Lb = [c for c in L if c[1] & b]
        if Lb: tag[(n,) + Lb[0]].add('first%d' % b); tag[(n,) + Lb[-1]].add('last%d' % b)
    if n >= 440:
        for c in L[:3]: tag[(n,) + c].add('low3')
    for c in rng.sample(L, min(4, len(L))): tag[(n,) + c].add('rand')
for line in open(root + '/checks/checks_OV.tsv'):
    n, M, mask = map(int, line.split()[:3]); tag[(n, M, mask)].add('lead')
    assert (M, mask) in cells[n]
for n in range(496, 597, 4):
    lo = (n * n + 1) // 2; hi = -(-55 * n * n // 100)
    for M in [lo] + rng.sample(range(lo + 1, hi), 2): tag[(n, M, 32)].add('extra496')
for k in sorted(tag): print(*k, ','.join(sorted(tag[k])), sep='\t')
