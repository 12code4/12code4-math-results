#!/usr/bin/env python3
"""r51_tables_claude.py -- R51 (referee of Entry 202), tables and audits (Claude Opus 5.5 agent, 2026-11-28).
stdlib only; shares no code with low_scope_claude.py.

  st                 Corollary ST-low form for every M in [125, 440] (composite, every prime >= 11 has p^2 < 7M;
                     at most 2 such primes with multiplicity), the non-ST list, compared with table_125_440.txt
  audit              settled / open lists rebuilt from the raw logs (log_*.txt) and survivor files (surv_*.txt.gz):
                     per-M survivor counts and (H, stage) histograms from the SURV lines vs the M lines
  dump OUT           write all survivors of settled M as "M a1 .. a7 H h stage s" (input for the C DP)
"""
import sys, os, gzip, glob, re
from collections import Counter, defaultdict

HERE = os.path.dirname(os.path.abspath(__file__))
LS = os.path.join(HERE, '..', 'results', 'low_scope_claude')


def factor(n):
    f = []
    d = 2
    while d * d <= n:
        while n % d == 0:
            f.append(d)
            n //= d
        d += 1
    if n > 1:
        f.append(n)
    return f


def st_form(y, M):
    f = factor(y)
    if len(f) < 2:
        return False
    big = [p for p in f if p >= 11]
    if len(big) > 2:
        return False
    return all(p * p < 7 * M for p in big)


def st():
    non = [M for M in range(125, 441) if not st_form(M, M)]
    yes = [M for M in range(125, 441) if st_form(M, M)]
    print('# ST-low: %d of 316 M not of ST form, %d of ST form' % (len(non), len(yes)))
    print('# non-ST in [125,264]: %d, in [265,440]: %d' % (sum(1 for M in non if M <= 264), sum(1 for M in non if M >= 265)))
    tab = {}
    for line in open(os.path.join(LS, 'table_125_440.txt')):
        if line.startswith('#') or not line.strip():
            continue
        w = line.split()
        tab[int(w[0])] = w[2]
    tabnon = sorted(M for M, s in tab.items() if s == 'NOSTRUCT')
    print('# table NOSTRUCT == my non-ST list:', tabnon == non)
    nprime = sum(1 for M in non if len(factor(M)) == 1)
    print('# of the non-ST M: %d prime, %d composite with a prime p >= 11, p^2 >= 7M' % (nprime, len(non) - nprime))
    print('NONST', ' '.join(map(str, non)))
    print('ST', ' '.join(map(str, yes)))


def read_logs():
    """M -> (verdict, survivors claimed, histogram dict, run)"""
    out = {}
    for fn in sorted(glob.glob(os.path.join(LS, 'log_*.txt'))):
        run = os.path.basename(fn)[4:-4]
        for line in open(fn):
            if not line.startswith('M '):
                continue
            w = line.split()
            M = int(w[1])
            verdict = w[-1]
            m = re.search(r'surv=(\d+)', line)
            ns = int(m.group(1)) if m else None
            hz = line.split('| zv ')[1].split(' |')[0]
            hist = {} if hz == '-' else {k: int(v) for k, v in (t.split(':') for t in hz.split(','))}
            out.setdefault(M, []).append((verdict, ns, hist, run, line.strip()))
    return out


def read_surv():
    """(run, M) -> list of (H, stage, tuple)"""
    out = defaultdict(list)
    for fn in sorted(glob.glob(os.path.join(LS, 'surv_*.txt.gz'))):
        run = os.path.basename(fn)[5:-7]
        with gzip.open(fn, 'rt') as fh:
            for line in fh:
                if not line.startswith('SURV'):
                    continue
                w = line.split()
                M, H, s = int(w[1]), int(w[3]), int(w[5])
                A = tuple(int(x) for x in w[7:])
                out[(run, M)].append((H, s, A))
    return out


def audit(dump=None):
    logs = read_logs()
    surv = read_surv()
    settled, bad = [], []
    tot = Counter()
    for M in range(125, 441):
        if not st_form(M, M):
            continue
        recs = [r for r in logs.get(M, []) if r[0] == 'SETTLED']
        if not recs:
            continue
        verdict, ns, hist, run, line = recs[-1]
        rows = surv.get((run, M), [])
        h2 = Counter('H%d@s%d' % (H, s) for H, s, _ in rows)
        sets = [A for _, _, A in rows]
        ok = (len(rows) == ns and dict(h2) == hist and len(set(sets)) == len(sets)
              and all(max(A) == M and len(set(A)) == 7 for A in sets) and all(H <= 9 for H, _, _ in rows))
        if not ok:
            bad.append((M, run, ns, len(rows), hist, dict(h2)))
        settled.append(M)
        for H, s, _ in rows:
            tot['H%d' % H] += 1
            tot['s%d' % s] += 1
        tot['surv'] += len(rows)
        if dump is not None:
            for H, s, A in rows:
                dump.write('%d %s H %d stage %d\n' % (M, ' '.join(map(str, A)), H, s))
    stM = [M for M in range(125, 441) if st_form(M, M)]
    openM = [M for M in stM if M not in settled]
    print('# audit: %d settled M (from log lines with verdict SETTLED), %d ST-form M not settled' % (len(settled), len(openM)))
    print('# every ST-form M in [265, 440] settled:', all(M in settled for M in stM if M >= 265))
    print('# settled below 265:', ' '.join(str(M) for M in settled if M < 265))
    print('OPEN', ' '.join(map(str, openM)))
    print('# per-M consistency failures (count / histogram / duplicates / max / H <= 9):', len(bad))
    for b in bad:
        print('BAD', b)
    print('# totals', dict(sorted(tot.items())))
    # other verdicts seen
    other = Counter(r[0].split('(')[0] for v in logs.values() for r in v if r[0] != 'SETTLED')
    print('# non-SETTLED log verdicts:', dict(other))


def cmp_c(cfile):
    """per-M comparison of the C checker's SURV sets with the lane's settled survivor sets"""
    logs = read_logs()
    surv = read_surv()
    lane = {}
    for M, recs in logs.items():
        rs = [r for r in recs if r[0] == 'SETTLED']
        if rs and 125 <= M <= 440:
            lane[M] = set(A for _, _, A in surv.get((rs[-1][3], M), []))
    mine = defaultdict(set)
    nlines = Counter()
    mlines = {}
    for line in open(cfile):
        w = line.split()
        if line.startswith('SURV'):
            M = int(w[1])
            mine[M].add(tuple(sorted(int(x) for x in w[2:9])))
            nlines[M] += 1
        elif line.startswith('M '):
            mlines[int(w[1])] = line.strip()
    done = sorted(mlines)
    bad = 0
    for M in done:
        a, b = lane.get(M), mine.get(M, set())
        if a is None:
            print('NOT_SETTLED_IN_LANE', M)
            continue
        if a != b or nlines[M] != len(b):
            bad += 1
            print('MISMATCH M %d lane %d C %d (C lines %d) only_lane %d only_C %d' % (
                M, len(a), len(b), nlines[M], len(a - b), len(b - a)))
    tot = sum(len(mine.get(M, ())) for M in done)
    print('# cmp %s: %d M compared, %d survivor sets in C, %d mismatching M' % (os.path.basename(cfile), len(done), tot, bad))
    big = sorted(done, key=lambda M: -len(mine.get(M, ())))[:8]
    print('# largest:', ', '.join('%d (%d)' % (M, len(mine.get(M, ()))) for M in big))


def gexempt(dumpfile, gsfile):
    """how many survivors use the NF2 exemption: a in G(M) for which NF2 (r_{A minus a}(b) composite > M/7 for all
    b != a) fails"""
    G = {}
    for line in open(gsfile):
        w = line.split()
        G[int(w[1])] = set(int(x) for x in w[2:])
    use = Counter()
    tot = Counter()
    for line in open(dumpfile):
        w = line.split()
        M = int(w[0])
        A = [int(x) for x in w[1:8]]
        if not G[M]:
            continue
        tot[M] += 1
        F = [set(factor(y)) for y in A]
        hit = False
        for a in range(7):
            if A[a] not in G[M]:
                continue
            for b in range(7):
                if b == a:
                    continue
                r, om = 1, 0
                for p in factor(A[b]):
                    if any(p in F[j] for j in range(7) if j != a and j != b):
                        r *= p
                        om += 1
                if om < 2 or 7 * r <= M:
                    hit = True
        if hit:
            use[M] += 1
    print('# survivors at settled M with G(M) nonempty: %d at %d M; of them %d need the NF2 exemption (at %d M)' % (
        sum(tot.values()), len(tot), sum(use.values()), len(use)))
    for M in sorted(tot):
        print('GEX M %d G %s surv %d exempt_needed %d' % (M, ','.join(map(str, sorted(G[M]))), tot[M], use[M]))


if __name__ == '__main__':
    if sys.argv[1] == 'gexempt':
        gexempt(sys.argv[2], sys.argv[3])
    elif sys.argv[1] == 'cmp':
        cmp_c(sys.argv[2])
    elif sys.argv[1] == 'st':
        st()
    elif sys.argv[1] == 'audit':
        audit()
    elif sys.argv[1] == 'dump':
        with open(sys.argv[2], 'w') as fh:
            audit(fh)
