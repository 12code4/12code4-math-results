# Pick the check cells of the n^2/2 bridge list: boundary cells (per n: first and last listed M, and for each type bit
# the last listed M with that bit set) and the hardest cells (lowest M at large n, where run050L's slowest points sit).
# usage: select_checks050.py bridge050_OV.tsv out.tsv
import sys, collections
rows = collections.defaultdict(list)
for l in open(sys.argv[1]):
    n, M, k = map(int, l.split()); rows[n].append((M, k))
pick = set(); why = collections.Counter()
for n, L in rows.items():
    L.sort()
    pick.add((n,) + L[0]); pick.add((n,) + L[-1]); why['first/last'] += 2
    for b in range(6):
        s = [x for x in L if x[1] >> b & 1]
        if s: pick.add((n,) + s[-1]); why['bit%d last' % (1 << b)] += 1
    if n >= 440:
        for x in L[:3]: pick.add((n,) + x)
        why['lowest3'] += 3
    if n == 476:
        for x in L:
            if 114040 <= x[0] <= 114100: pick.add((n,) + x)
with open(sys.argv[2], 'w') as f:
    for t in sorted(pick): f.write('%d\t%d\t%d\n' % t)
print(len(pick), 'cells over', len(rows), 'n;', dict(why))
