#!/usr/bin/env python3
"""Resample of the finished n^2/2 bridge run with the second program fcheck (written separately from cert2g).
select: writes the cell list:  (A) every cell with 101 <= n <= 140; (B) every cell of bridge050_n15_100 (n <= 100);
        (C) 30 seeded-random cells per batch b000-b070 not in (A) and not in the checker's earlier 2,733 cells.
compare: checks that fcheck ran every selected cell once, and compares with the stored cert2g lines (all four
        machines, and checks/n15_100_out.txt.gz): |G+|, number of small values, number of big values, verdict
        (X = 0 <-> PASS).
usage (from problems/erdos-708):  fcheck_resample.py select n15_100.tsv OUT/cells.tsv
                                  fcheck_resample.py compare OUT/cells.tsv OUT/out_o*.txt"""
import sys, gzip, glob, random, re
R = 'results/hall_dec3/bridge050'
def batch_cells(b):
    return [tuple(map(int, l.split()[:3])) for l in gzip.open(f'{R}/batches/{b}.tsv.gz', 'rt')]
B = [f'b{i:03d}' for i in range(71)]
if sys.argv[1] == 'select':
    small, out = sys.argv[2], sys.argv[3]
    done = {tuple(map(int, l.split('\t')[:3])) for l in open('results/hall_dec3/bridge050/checks/fcheck_sample/cells_sample.tsv')}
    tag = {}
    for b in B:
        cells = batch_cells(b)
        for c in cells:
            if c[0] <= 140: tag[c] = f'{b},n<=140'
        pool = [c for c in cells if c[0] > 140 and c not in done]
        rnd = random.Random(f'20261209-{b}')
        for c in rnd.sample(pool, min(30, len(pool))): tag[c] = f'{b},rand'
    for l in open(small):
        c = tuple(map(int, l.split()[:3])); tag[c] = 'n15_100'
    with open(out, 'w') as f:
        for c in sorted(tag): f.write(f'{c[0]}\t{c[1]}\t{c[2]}\t{tag[c]}\n')
    print('selected', len(tag), {k: sum(v.endswith(k) for v in tag.values()) for k in ('n<=140', 'rand', 'n15_100')})
    sys.exit()
cells = {tuple(map(int, l.split('\t')[:3])): l.split('\t')[3].strip() for l in open(sys.argv[2])}
mine = {}
for f in sys.argv[3:]:
    for line in open(f):
        t = line.split(); k = tuple(map(int, t[:3])); d = dict(x.split('=') for x in t[4:])
        assert k not in mine, k
        mine[k] = (t[3], int(d['G']), int(d['ns']), int(d['B']), float(d['t']))
print('selected', len(cells), 'run', len(mine), 'missing', len(set(cells) - set(mine)), 'extra', len(set(mine) - set(cells)))
lead = {}
srcs = glob.glob(f'{R}/*/b0*/o*.txt.gz') + [f'{R}/checks/n15_100_out.txt.gz']
pat = re.compile(r'(\d+)\s+(\d+)\s+(\d+)\s+G=(\d+) small=(\d+) big=(\d+) .* X=(\d+) ')
for f in srcs:
    for line in gzip.open(f, 'rt'):
        m = pat.match(line)
        if m:
            g = tuple(map(int, m.groups()))
            if g[:3] in cells: lead[g[:3]] = g[3:]
bad = []; nopass = []
for k in sorted(cells):
    if k not in mine or k not in lead: bad.append((k, 'absent')); continue
    G, s, b, X = lead[k]; v = mine[k]
    if (G, s, b) != v[1:4] or (X == 0) != (v[0] == 'PASS'): bad.append((k, lead[k], v))
    if v[0] != 'PASS': nopass.append(k)
print('stored cert2g lines found', len(lead), 'mismatches', len(bad))
for x in bad[:20]: print('MISMATCH', x)
print('fcheck not PASS at', nopass)
print('fcheck core-s', round(sum(v[4] for v in mine.values())), 'slowest', max((v[4], k) for k, v in mine.items()))
grp = {}
for k, t in cells.items():
    g = t.split(',')[-1]; grp.setdefault(g, [0, 0]); grp[g][0] += 1; grp[g][1] += mine.get(k, ('',))[0] == 'PASS'
print('by group (selected, PASS):', grp)
print('RESULT:', 'AGREE' if not bad and len(mine) == len(cells) else 'DISAGREE')
