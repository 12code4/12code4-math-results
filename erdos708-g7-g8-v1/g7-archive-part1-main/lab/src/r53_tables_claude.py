#!/usr/bin/env python3
"""r53_tables_claude.py -- R53 (AI referee of Entry 207, g(7) low lane 2), audits and comparisons.
Claude Opus 5.5 agent, 2026-11-28.  stdlib only; shares no code with low_scope_claude.py or the low2_* scripts.

  audit              Entry 202 open list rebuilt from the raw logs of results/low_scope_claude (own ST-low test,
                     own log parser), the 146 non-ST M, Entry 207's 61 M from results/low2_claude (one final log line
                     each, verdict SETTLED, survivor file complete and consistent with the log line), and the union
                     check: every M in [125, 440] is covered by exactly one of ST-low / Entry 202 / Entry 207
  cmp CFILE          per-M comparison of R51's C checker output (SURV + M lines) with Entry 207's survivor sets and
                     log fields (|C|, |Z|, NF0 / NF2 kills, survivors)
  dump OUT [H9PAIR]  all Entry 207 survivors as "M a1 .. a7 H h stage s" (a sorted, M ascending), input for R50's DP;
                     with H9PAIR only those with logged H = 9 or stage >= 1
  cmpdp IN OUT       R50 DP output vs the dumped (H, stage): line-by-line equality, histogram, max H
"""
import sys, os, gzip, glob, re
from collections import Counter, defaultdict

HERE = os.path.dirname(os.path.abspath(__file__))
LS = os.path.join(HERE, '..', 'results', 'low_scope_claude')
L2 = os.path.join(HERE, '..', 'results', 'low2_claude')


def factor(n):
    f, d = [], 2
    while d * d <= n:
        while n % d == 0:
            f.append(d)
            n //= d
        d += 1 if d == 2 else 2
    if n > 1:
        f.append(n)
    return f


def st_form(M):
    """Corollary ST-low form of M itself (M composite; <= 2 primes >= 11 with multiplicity, each with p^2 < 7M)"""
    f = factor(M)
    if len(f) < 2:
        return False
    big = [p for p in f if p >= 11]
    return len(big) <= 2 and all(p * p < 7 * M for p in big)


def parse_mline(line):
    w = line.split()
    m = re.search(r'(SETTLED\S*|OPEN\S*|INCOMPLETE_DP\S*|SKIP_EST\S*|TIMEOUT_SEARCH)', line)
    d = {'M': int(w[1]), 'verdict': m.group(1) if m else '?'}
    for key in ('|C|', '|Z|', 'leaves', 'surv'):
        m = re.search(re.escape(key) + r'=(\d+)', line)
        d[key] = int(m.group(1)) if m else None
    m = re.search(r'kills=(\S+)', line)
    d['kills'] = {} if (not m or m.group(1) == '-') else {k: int(v) for k, v in (t.split(':') for t in m.group(1).split(','))}
    hz = line.split('| zv ')[1].split(' |')[0] if '| zv ' in line else '-'
    d['hist'] = {} if hz == '-' else {k: int(v) for k, v in (t.split(':') for t in hz.split(','))}
    return d


def read_lane_logs(directory):
    out = defaultdict(list)
    for fn in sorted(glob.glob(os.path.join(directory, 'log_*.txt'))):
        run = os.path.basename(fn)[4:-4]
        for line in open(fn):
            if line.startswith('M '):
                d = parse_mline(line)
                d['run'] = run
                out[d['M']].append(d)
    return out


def read_low2_surv(M):
    """list of (H, stage, sorted tuple); raises on a damaged gzip stream"""
    rows = []
    with gzip.open(os.path.join(L2, 'surv_low2_M%d.txt.gz' % M), 'rt') as fh:
        for line in fh:
            if not line.strip():
                continue
            w = line.split()
            assert w[0] == 'SURV' and int(w[1]) == M and w[2] == 'H' and w[4] == 'stage' and w[6] == ':', line
            rows.append((int(w[3]), int(w[5]), tuple(sorted(int(x) for x in w[7:]))))
    return rows


def low2_Ms():
    return sorted(int(re.search(r'_M(\d+)\.txt\.gz$', f).group(1)) for f in glob.glob(os.path.join(L2, 'surv_low2_M*.txt.gz')))


def audit():
    allM = list(range(125, 441))
    nonst = [M for M in allM if not st_form(M)]
    stM = [M for M in allM if st_form(M)]
    print('# ST-low: %d non-ST M (%d prime), %d ST-form; non-ST in [125,264]: %d' % (
        len(nonst), sum(1 for M in nonst if len(factor(M)) == 1), len(stM), sum(1 for M in nonst if M <= 264)))
    # Entry 202: settled = ST-form M with a SETTLED line whose survivor count and histogram match its SURV lines
    logs = read_lane_logs(LS)
    surv202 = defaultdict(list)
    for fn in sorted(glob.glob(os.path.join(LS, 'surv_*.txt.gz'))):
        run = os.path.basename(fn)[5:-7]
        with gzip.open(fn, 'rt') as fh:
            for line in fh:
                if line.startswith('SURV'):
                    w = line.split()
                    surv202[(run, int(w[1]))].append((int(w[3]), int(w[5])))
    set202, bad202 = [], []
    for M in stM:
        recs = [d for d in logs.get(M, []) if d['verdict'] == 'SETTLED']
        if not recs:
            continue
        d = recs[-1]
        rows = surv202.get((d['run'], M), [])
        h = Counter('H%d@s%d' % r for r in rows)
        if len(rows) != d['surv'] or dict(h) != d['hist'] or any(H >= 10 for H, _ in rows):
            bad202.append(M)
        set202.append(M)
    open202 = [M for M in stM if M not in set202]
    print('# Entry 202 (raw logs): %d settled ST-form M, %d open; consistency failures %d' % (len(set202), len(open202), len(bad202)))
    print('OPEN202', ' '.join(map(str, open202)))
    # Entry 207
    l2logs = read_lane_logs(L2)
    m207 = low2_Ms()
    print('# Entry 207: %d survivor files; %d M with log lines; M lines per M: %s' % (
        len(m207), len(l2logs), dict(Counter(len(v) for v in l2logs.values()))))
    print('# Entry 207 M list == Entry 202 open list:', sorted(l2logs) == open202 and m207 == open202)
    tot = Counter()
    bad = []
    for M in sorted(l2logs):
        recs = l2logs[M]
        d = recs[-1]
        problems = []
        if len(recs) != 1:
            problems.append('lines=%d' % len(recs))
        if d['verdict'] != 'SETTLED':
            problems.append('verdict=%s' % d['verdict'])
        try:
            rows = read_low2_surv(M)
        except Exception as e:  # truncated / damaged file
            problems.append('read:%r' % e)
            rows = []
        h = Counter('H%d@s%d' % (H, s) for H, s, _ in rows)
        sets = [A for _, _, A in rows]
        if len(rows) != d['surv']:
            problems.append('count %d vs log %s' % (len(rows), d['surv']))
        if dict(h) != d['hist']:
            problems.append('hist')
        if len(set(sets)) != len(sets):
            problems.append('dups')
        if not all(len(set(A)) == 7 and max(A) == M and min(A) > M // 7 for A in sets):
            problems.append('shape')
        if any(H >= 10 for H, _, _ in rows):
            problems.append('H>=10')
        if problems:
            bad.append((M, problems))
        tot['surv'] += len(rows)
        tot['leaves'] += d['leaves'] or 0
        for H, s, _ in rows:
            tot['H%d' % H] += 1
            if s >= 1:
                tot['stage>=1'] += 1
            if s >= 2:
                tot['stage>=2'] += 1
        if not rows:
            tot['zeroM'] += 1
    print('# Entry 207 per-M failures (lines / verdict / gzip / count / hist / dups / shape / H>=10):', len(bad))
    for b in bad:
        print('BAD207', b)
    print('# Entry 207 totals', dict(sorted(tot.items())))
    print('# Entry 207 M without survivors:', ' '.join(str(M) for M in sorted(l2logs) if l2logs[M][-1]['surv'] == 0))
    other = Counter(d['verdict'] for v in l2logs.values() for d in v)
    print('# Entry 207 verdicts:', dict(other))
    cov = Counter()
    for M in allM:
        k = (M in nonst) + (M in set202) + (M in l2logs and not any(b[0] == M for b in bad))
        cov[k] += 1
    print('# coverage of [125, 440] by ST-low / Entry 202 / Entry 207: M covered k times:', dict(cov),
          '-> every M covered exactly once:', cov.get(1, 0) == 316)
    print('# split: %d non-ST + %d Entry 202 + %d Entry 207 = %d' % (len(nonst), len(set202), len(l2logs), len(nonst) + len(set202) + len(l2logs)))


def cmp_c(cfile):
    l2 = read_lane_logs(L2)
    mine, mlines, nl = defaultdict(set), {}, Counter()
    for line in open(cfile):
        w = line.split()
        if line.startswith('SURV'):
            M = int(w[1])
            mine[M].add(tuple(sorted(int(x) for x in w[2:9])))
            nl[M] += 1
        elif line.startswith('M '):
            mlines[int(w[1])] = {w[i]: w[i + 1] for i in range(2, len(w) - 1, 2)}
    bad = 0
    tot = Counter()
    for M in sorted(mlines):
        lane = set(A for _, _, A in read_low2_surv(M))
        c = mlines[M]
        d = l2[M][-1]
        diffs = []
        if lane != mine[M] or nl[M] != len(mine[M]):
            diffs.append('sets lane %d C %d only_lane %d only_C %d' % (len(lane), len(mine[M]), len(lane - mine[M]), len(mine[M] - lane)))
        for ck, lk in (('C', '|C|'), ('Z', '|Z|'), ('surv', 'surv')):
            if int(c[ck]) != d[lk]:
                diffs.append('%s C %s lane %s' % (ck, c[ck], d[lk]))
        for ck, lk in (('kill_nf0', 'nf0'), ('kill_nf2', 'nf2')):
            if int(c[ck]) != d['kills'].get(lk, 0):
                diffs.append('%s C %s lane %s' % (ck, c[ck], d['kills'].get(lk, 0)))
        if int(c['kill_sm']) != d['kills'].get('sm', 0):
            diffs.append('sm C %s lane %s' % (c['kill_sm'], d['kills'].get('sm', 0)))
        if diffs:
            bad += 1
            print('MISMATCH M %d: %s' % (M, '; '.join(diffs)))
        for k in ('leaves', 'pruned', 'kill_sm', 'kill_nf2p', 'kill_nf0', 'kill_nf2', 'surv'):
            tot[k] += int(c[k])
        tot['cpu'] += float(c['cpu'])
    print('# cmp %s: %d M compared (of %d in Entry 207), %d mismatching M' % (os.path.basename(cfile), len(mlines), len(l2), bad))
    print('# C totals', dict(sorted(tot.items())))
    missing = sorted(set(l2) - set(mlines))
    print('# Entry 207 M not in this C run:', ' '.join(map(str, missing)) or '-')


def dump(out, h9pair=False):
    n = 0
    with open(out, 'w') as fh:
        for M in low2_Ms():
            for H, s, A in read_low2_surv(M):
                if h9pair and not (H == 9 or s >= 1):
                    continue
                fh.write('%d %s H %d stage %d\n' % (M, ' '.join(map(str, A)), H, s))
                n += 1
    print('# dumped %d sets to %s (h9pair=%s)' % (n, out, h9pair))


def cmpdp(inp, outp):
    a = [l for l in open(inp) if not l.startswith('#')]
    b = [l for l in open(outp) if not l.startswith('#')]
    diff = [(x, y) for x, y in zip(a, b) if x.split() != y.split()]
    hist = Counter()
    maxH = 0
    perM = defaultdict(int)
    for y in b:
        w = y.split()
        H, s = int(w[9]), int(w[11])
        hist['H%d@s%d' % (H, s)] += 1
        maxH = max(maxH, H)
        perM[int(w[0])] = max(perM[int(w[0])], H)
    print('# cmpdp: %d input lines, %d output lines, %d differing (H, stage) lines; max H %d; histogram %s' % (
        len(a), len(b), len(diff) + abs(len(a) - len(b)), maxH, dict(sorted(hist.items()))))
    print('# M with max H per M: %s' % dict(Counter(perM.values())))
    for x, y in diff[:20]:
        print('DIFF in: %s   out: %s' % (x.strip(), y.strip()))


if __name__ == '__main__':
    m = sys.argv[1]
    if m == 'audit':
        audit()
    elif m == 'cmp':
        cmp_c(sys.argv[2])
    elif m == 'dump':
        dump(sys.argv[2], len(sys.argv) > 3 and sys.argv[3] == 'H9PAIR')
    elif m == 'cmpdp':
        cmpdp(sys.argv[2], sys.argv[3])
