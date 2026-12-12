#!/usr/bin/env python3
"""r50_cmp_claude.py -- R50: compare lane 4's per-M logs (results/ms_lane4_claude/log_w*.txt, surv_w*.txt) with the
R48 C checker's output (src/r48_ms_check_claude.c mode mid) on [448, 3499].  Claude Opus 5.5 agent, 2026-11-28.

  r50_cmp_claude.py C_OUT1 [C_OUT2 ...]    writes results/r50_claude/cmp_448_3499.txt and survivors_r48.txt
"""
import os, re, sys, glob
from collections import Counter

HERE = os.path.dirname(os.path.abspath(__file__))
L4 = os.path.join(HERE, '..', 'results', 'ms_lane4_claude')
OUT = os.path.join(HERE, '..', 'results', 'r50_claude')

lane = {}
for f in glob.glob(os.path.join(L4, 'log_w*.txt')):
    for line in open(f):
        if not line.startswith('M '):
            continue
        t = line.split()
        M, grp, kind = int(t[1]), t[2], t[3]
        d = {'grp': grp, 'kind': kind}
        if kind in ('NOSEED', 'DONE'):
            d['C'] = int(re.search(r'\|C\|=(\d+)', line).group(1))
            d['Z'] = int(re.search(r'\|Z\|=(\d+)', line).group(1))
            d['nf2p'] = int(re.search(r'nf2p (\d+)', line).group(1))
            d['nf02'] = int(re.search(r'nf02 (\d+)', line).group(1))
        if kind == 'DONE':
            d['seeds'] = re.search(r'seeds=(\S+)', line).group(1)
            d['leaves'] = int(re.search(r'leaves=(\d+)', line).group(1))
            d['surv'] = int(re.search(r'surv=(\d+)', line).group(1))
        assert M not in lane, M
        lane[M] = d
lsurv = Counter()
lsurv_info = {}
for f in glob.glob(os.path.join(L4, 'surv_w*.txt')):
    for line in open(f):
        if line.startswith('SURV'):
            t = line.split()
            M = int(t[1])
            A = tuple(sorted(map(int, t[2:9])))
            lsurv[(M, A)] += 1
            lsurv_info[(M, A)] = (int(t[10]), int(t[12]))

cm = {}
csurv = Counter()
summ = []
for f in sys.argv[1:]:
    for line in open(f):
        if line.startswith('SURV'):
            t = line.split()
            csurv[(int(t[1]), tuple(sorted(map(int, t[2:9]))))] += 1
        elif line.startswith('M '):
            m = re.match(r'M (\d+) beta (\d) C (\d+) Z (\d+) seeds (-?\d+) (\w+) cl (\d+) cl_sm (\d+) cl_sm_nf2p (\d+) '
                         r'surv (\d+) \| nosm: nf2p (\d+) surv (\d+)', line)
            v = list(map(int, [m.group(i) for i in (1, 2, 3, 4, 5)])) + [m.group(6)] + \
                list(map(int, [m.group(i) for i in range(7, 13)]))
            cm[v[0]] = dict(zip(['M', 'beta', 'C', 'Z', 'seeds', 'st', 'cl', 'cl_sm', 'cl_sm_nf2p', 'surv',
                                 'nosm_nf2p', 'nosm_surv'], v))
        elif line.startswith('#'):
            summ.append(line.strip())

mism = []
kinds = Counter()
tot = Counter()
for M in range(448, 3500):
    L = lane.get(M)
    c = cm.get(M)
    if L is None:
        mism.append((M, 'missing in lane'))
        continue
    if c is None:
        kinds['NOSTRUCT'] += 1
        if L['kind'] != 'NOSTRUCT':
            mism.append((M, 'lane %s, C NOSTRUCT' % L['kind']))
        continue
    kinds[c['st']] += 1
    tot['beta%d' % c['beta']] += 1
    if L['kind'] == 'NOSTRUCT':
        mism.append((M, 'lane NOSTRUCT, C %s' % c['st']))
        continue
    if (L['C'], L['Z']) != (c['C'], c['Z']):
        mism.append((M, 'C/Z %s vs %s' % ((L['C'], L['Z']), (c['C'], c['Z']))))
    if c['st'] == 'NOSEED':
        if L['kind'] != 'NOSEED':
            mism.append((M, 'kind'))
        continue
    if L['kind'] != 'DONE':
        mism.append((M, 'kind'))
        continue
    lseeds = -1 if L['seeds'] == 'M' else int(L['seeds'])
    if lseeds != c['seeds']:
        mism.append((M, 'seeds %s vs %s' % (lseeds, c['seeds'])))
    got = (L['leaves'], L['nf2p'], L['nf02'], L['surv'])
    exp = (c['cl_sm'], c['cl_sm'] - c['cl_sm_nf2p'], c['cl_sm_nf2p'] - c['surv'], c['surv'])
    if got != exp:
        mism.append((M, 'counts lane %s C %s' % (got, exp)))
    tot['leaves_sm'] += c['cl_sm']
    tot['leaves_all'] += c['cl']
    tot['nf2p_killed'] += c['cl_sm'] - c['cl_sm_nf2p']
    tot['nf02_killed'] += c['cl_sm_nf2p'] - c['surv']
    tot['surv'] += c['surv']
    tot['nosm_surv'] += c['nosm_surv']
    tot['nosm_nf2p'] += c['nosm_nf2p']
    if c['cl'] != c['cl_sm']:
        tot['M_where_SM_removes_cliques'] += 1
    if c['nosm_surv'] != c['surv']:
        tot['M_where_SM_removes_survivors'] += 1
    if c['surv']:
        tot['M_with_surv'] += 1
    if L['grp'] == 'open':
        tot['open_DONE'] += 1

sl, sc = set(lsurv), set(csurv)
lines = ['# R50: lane-4 logs vs the R48 C checker (src/r48_ms_check_claude.c, sha256 of source in note) on [448, 3499]',
         '# C summaries: ' + ' | '.join(summ),
         'M compared: %d; lane entries %d; C-printed (ST form) %d' % (3052, len(lane), len(cm)),
         'kinds (C): %s' % dict(kinds),
         'totals (C): %s' % dict(tot),
         'per-M mismatches: %d %s' % (len(mism), mism[:30]),
         'survivor sets: lane %d (distinct %d, dup %d), C %d (distinct %d, dup %d); lane-only %d, C-only %d' % (
             sum(lsurv.values()), len(sl), sum(v - 1 for v in lsurv.values()), sum(csurv.values()), len(sc),
             sum(v - 1 for v in csurv.values()), len(sl - sc), len(sc - sl)),
         'lane-only examples %s; C-only examples %s' % (sorted(sl - sc)[:5], sorted(sc - sl)[:5])]
open_lane = sorted(M for M, d in lane.items() if d['grp'] == 'open')
lines.append('open M: %d; C kinds at open M: %s; beta(M) at open M (C): %s' % (
    len(open_lane), dict(Counter(cm[M]['st'] if M in cm else 'NOSTRUCT' for M in open_lane)),
    dict(Counter(cm[M]['beta'] if M in cm else -1 for M in open_lane))))
lines.append('open M with survivors (C): %s' % {M: cm[M]['surv'] for M in open_lane if M in cm and cm[M]['surv']})
print('\n'.join(lines))
with open(os.path.join(OUT, 'cmp_448_3499.txt'), 'w') as fh:
    fh.write('\n'.join(lines) + '\n')
with open(os.path.join(OUT, 'survivors_r48.txt'), 'w') as fh:
    fh.write('# the survivor 7-sets of the R48 C checker on [448, 3499] (M, then the 7 elements sorted)\n')
    for (M, A) in sorted(sc):
        fh.write('%d %s\n' % (M, ' '.join(map(str, A))))
