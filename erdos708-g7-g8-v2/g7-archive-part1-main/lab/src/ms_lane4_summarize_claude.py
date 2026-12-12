#!/usr/bin/env python3
"""ms_lane4_summarize_claude.py -- per-M table and totals of the ms lane 4 worker logs (Claude Opus 5.5, 2026-11-28).
usage: ms_lane4_summarize_claude.py OUT_TABLE"""
import sys, os, re, glob
from collections import Counter

HERE = os.path.dirname(os.path.abspath(__file__))
RES = os.path.join(HERE, '..', 'results', 'ms_lane4_claude')
rows = {}
for fn in sorted(glob.glob(os.path.join(RES, 'log_w*.txt'))):
    for line in open(fn):
        if not line.startswith('M '):
            continue
        t = line.split()
        M, g = int(t[1]), t[2]
        if t[3] == 'NOSTRUCT':
            rows[M] = (g, 'NOSTRUCT', '-', '-', '-', '-', '-', '-', '-', '-', 'MS(ST)')
            continue
        kind = t[3]
        C = re.search(r'\|C\|=(\d+)', line).group(1)
        Zc = re.search(r'\|Z\|=(\d+)', line).group(1)
        sd = re.search(r'seeds=(\S+)', line)
        lv = re.search(r'leaves=(\d+)', line)
        sv = re.search(r'surv=(\d+)', line)
        nf2p = re.search(r'nf2p (\d+)', line).group(1)
        nf02 = re.search(r'nf02 (\d+)', line).group(1)
        zv = re.search(r'\| zv (\S+) \|', line).group(1)
        verdict = t[-1]
        rows[M] = (g, kind, C, Zc, sd.group(1) if sd else '0', lv.group(1) if lv else '0', nf2p, nf02,
                   sv.group(1) if sv else '0', zv, verdict)
tot = Counter()
opens = Counter()
with open(sys.argv[1], 'w') as fh:
    fh.write('# per-M table of results/ms_lane4_claude/log_w*.txt (src/ms_lane4_summarize_claude.py)\n')
    fh.write('# M group kind |C| |Z| seeds leaves(6-cliques through a seed, <=1 SM flag) killed_NF2p killed_NF0/NF2 '
             'survivors ZV(H@peelstage:count) verdict\n')
    for M in sorted(rows, reverse=True):
        r = rows[M]
        fh.write('%d %s\n' % (M, ' '.join(r)))
        tot[(r[0], r[-1])] += 1
        if r[1] not in ('NOSTRUCT',):
            tot['leaves'] += int(r[5])
            tot['nf2p'] += int(r[6])
            tot['nf02'] += int(r[7])
            tot['surv'] += int(r[8])
            for part in r[9].split(','):
                if part != '-':
                    k, c = part.split(':')
                    tot['zv ' + k] += int(c)
            tot['kind ' + r[1]] += 1
    lo, hi = min(rows), max(rows)
    missing = [M for M in range(448, 3500) if M not in rows]
    fh.write('# covered %d M, range of covered M [%d, %d]; uncovered M in [448, 3499]: %d %s\n' % (
        len(rows), lo, hi, len(missing), ' '.join(map(str, missing[:60])) + (' ...' if len(missing) > 60 else '')))
    fh.write('# totals %s\n' % dict(sorted((str(k), v) for k, v in tot.items())))
print(dict(sorted((str(k), v) for k, v in tot.items())))
print('covered', len(rows), 'missing', len([M for M in range(448, 3500) if M not in rows]))
