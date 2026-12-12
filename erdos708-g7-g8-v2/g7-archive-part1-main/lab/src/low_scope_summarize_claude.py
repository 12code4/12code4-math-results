#!/usr/bin/env python3
"""low_scope_summarize_claude.py -- per-M table for results/low_scope_claude (Claude Opus 5.5 agent, 2026-11-28).

Reads log_*_w*.txt (all runs; the last complete line per M wins only if SETTLED), lists every M in [125, 440] with its
status: NOSTRUCT (not of ST-low form; settled by ST-low), SETTLED (exhaustive search, every survivor H_ZV <= 9),
OPEN / INCOMPLETE / not run.  Prints totals, survivor and H histograms, and CPU per M (search + dp).
usage: low_scope_summarize_claude.py [OUT]
"""
import sys, os, re, glob
from collections import Counter

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import largeM3_ms_claude as L

RES = os.path.join(HERE, '..', 'results', 'low_scope_claude')


def main():
    out = open(sys.argv[1], 'w') if len(sys.argv) > 1 else sys.stdout
    spf = list(range(441))
    for i in range(2, 21):
        if spf[i] == i:
            for j in range(i * i, 441, i):
                if spf[j] == j:
                    spf[j] = i
    rec = {}
    for fn in sorted(glob.glob(os.path.join(RES, 'log_*_w*.txt'))):
        run = os.path.basename(fn)[4:-4]
        for line in open(fn):
            if not line.startswith('M '):
                continue
            t = line.split()
            M = int(t[1])
            verdict = line.strip().split('|')[-1].strip()
            m = re.search(r'surv=(\d+)', line)
            s = re.search(r'search ([\d.]+) dp ([\d.]+)', line)
            zv = re.search(r'\| zv (\S+) \|', line)
            r = dict(run=run, verdict=verdict, surv=int(m.group(1)) if m else 0,
                     cpu=(float(s.group(1)) + float(s.group(2))) if s else 0.0, zv=zv.group(1) if zv else '-',
                     memo=not run.startswith(('p1', 'p2', 'p3', 'val')))
            if M not in rec or verdict == 'SETTLED':
                rec[M] = r
    tot = Counter()
    hist = Counter()
    cpu_set = 0.0
    out.write('# M  ST  status  run  survivors  cpu(search+dp, s)  memoDP  ZV-histogram\n')
    for M in range(125, 441):
        st = L.structured(M, M, spf) is not None
        r = rec.get(M)
        if not st:
            status = 'NOSTRUCT'
        elif r is None:
            status = 'NOTRUN'
        else:
            status = r['verdict']
        tot[status] += 1
        if r and st:
            for kv in r['zv'].split(','):
                if ':' in kv:
                    k, v = kv.split(':')
                    hist[k.split('@')[0]] += int(v)
            if status == 'SETTLED':
                cpu_set += r['cpu']
                tot['surv_settled'] += r['surv']
        out.write('%d %s %s %s %s %s %s %s\n' % (
            M, 'Y' if st else 'N', status, r['run'] if r else '-', r['surv'] if r else '-',
            '%.1f' % r['cpu'] if r else '-', ('memo' if r['memo'] else 'plain') if r else '-',
            r['zv'] if r else '-'))
    out.write('# totals %s\n' % dict(sorted(tot.items())))
    out.write('# H_ZV histogram over all logged survivors (settled and partial): %s\n' % dict(sorted(hist.items())))
    out.write('# cpu of settled M (search + dp, as logged): %.1f s\n' % cpu_set)


if __name__ == '__main__':
    main()
