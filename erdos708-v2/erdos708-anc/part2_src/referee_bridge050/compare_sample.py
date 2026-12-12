#!/usr/bin/env python3
"""Compare the second checker's outputs (fcheck) with the lead's stored cert2g outputs on the common cells:
G+ size, number of small values, number of big values, and verdict (X = 0 <-> PASS).  Also checks coverage of
cells_sample.tsv by the fcheck outputs."""
import gzip, glob, re, sys
R = 'results/hall_dec3/'
mine = {}
for f in sorted(glob.glob(R + 'bridge050/checks/fcheck_sample/out_o*.txt')):
    for line in open(f):
        t = line.split(); k = tuple(map(int, t[:3])); d = dict(x.split('=') for x in t[4:])
        assert k not in mine; mine[k] = (t[3], int(d['G']), int(d['ns']), int(d['B']), int(d['X']), float(d['t']))
want = {tuple(map(int, l.split('\t')[:3])): l.rstrip('\n').split('\t')[3] for l in open(R + 'bridge050/checks/fcheck_sample/cells_sample.tsv')}
print('cells selected', len(want), 'run', len(mine), 'missing', len(set(want) - set(mine)), 'extra', len(set(mine) - set(want)))
print('PASS', sum(v[0] == 'PASS' for v in mine.values()), 'FAIL', [k for k, v in mine.items() if v[0] != 'PASS'])
print('core-s', round(sum(v[5] for v in mine.values())), 'slowest', max((v[5], k) for k, v in mine.items()))
bytag = {}
for k, tg in want.items():
    for x in tg.split(','): bytag.setdefault(x, [0, 0]); bytag[x][0] += 1; bytag[x][1] += k in mine and mine[k][0] == 'PASS'
print('by tag (selected, passed):', {k: tuple(v) for k, v in sorted(bytag.items())})
lead = {}
srcs = [R + 'bridge050/checks/checks_out.txt.gz'] + sorted(glob.glob(R + 'bridge050/sizing/pilot_o*.txt'))
for f in srcs:
    for line in (gzip.open(f, 'rt') if f.endswith('.gz') else open(f)):
        m = re.match(r'(\d+)\s+(\d+)\s+(\d+)\s+G=(\d+) small=(\d+) big=(\d+) .* X=(\d+) ', line)
        if m: g = list(map(int, m.groups())); lead[tuple(g[:3])] = tuple(g[3:])
common = sorted(set(lead) & set(mine)); bad = 0
for k in common:
    G, s, b, X = lead[k]; v = mine[k]
    if (G, s, b) != v[1:4] or (X == 0) != (v[0] == 'PASS'): bad += 1; print('MISMATCH', k, lead[k], v)
print('lead cells parsed', len(lead), 'common', len(common), 'mismatches', bad)
