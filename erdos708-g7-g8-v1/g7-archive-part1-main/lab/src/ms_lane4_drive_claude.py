#!/usr/bin/env python3
"""ms_lane4_drive_claude.py -- g(7), Lemma MS per M below 3500 (lane 4; Claude Opus 5.5 agent, 2026-11-28).  stdlib.

Runs Entry 197's per-M search (largeM3_ms_claude.check_M, unchanged: ST structure, cascade pair statement, Lemma SM,
NF2', NF0/NF2) on a queue of M, and the refereed ZV DP (largeM_nfsample_claude.staged: l3_zv_claude.dp in mode 'zv'
with peel stages (), (2,), (2,3), (2,3,4)) on every search survivor.  Per M it records |C| (ST candidates), |Z|
(candidates not pair packable with M), seeds, leaves (6-cliques through a seed with <= 1 SM flag), the leaves killed by
NF2' and by NF0/NF2, the survivors, and for each survivor (H_ZV, peel stage).

  queue  OUT                 write the queue: open part-B M in [448, 3499] (top down), then every other M in
                             [448, 3499] (top down)
  work   W QUEUE CAP TLIM    worker W: claims M from QUEUE (O_EXCL claim files), stops when the CPU ledger of
                             results/ms_lane4_claude/cpu_*.txt reaches CAP core-s; per-M DFS CPU limit TLIM s
  open                       print the reconstructed open part-B list (scan of results/, see notes)
"""
import sys, os, re, time, glob
from collections import Counter

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import largeM3_ms_claude as L
import largeM_nfsample_claude as NFS

RES = os.path.join(HERE, '..', 'results', 'ms_lane4_claude')
ROOT = os.path.join(HERE, '..', 'results')


def reconstruct_open():
    """open part-B M = results/partb_setlemma/open565_M.txt minus every M with a complete run that settled it: a
    STAT line (zienum / zvenum, with a zi_cut field) with uncovered 0 and l3_cut_zrzi_uncovered 0 (or
    l3_cut_zr_uncovered 0 where the former is absent), or an 'M m pool p residue 0' line whose STAT in the same file
    has the l3 counter 0.  Knuth-probe files and the zero-leaf recount data are skipped."""
    open565 = [int(x) for x in open(os.path.join(ROOT, 'partb_setlemma', 'open565_M.txt')).read().split()
               if x.isdigit()]
    settled = set()
    for dp, dn, fn in os.walk(ROOT):
        if os.path.abspath(dp).startswith(os.path.abspath(RES)):
            continue
        for f in fn:
            p = os.path.join(dp, f)
            if p.endswith('.gz') or 'knuth' in f or 'recount' in f:
                continue
            try:
                lines = open(p, errors='ignore').read().splitlines()
            except OSError:
                continue
            l3, res0 = {}, set()
            for line in lines:
                if 'STAT M ' in line:
                    t = line[line.index('STAT M '):].split()
                    d = {}
                    for i in range(1, len(t) - 1):
                        if re.fullmatch(r'[a-z_0-9]+', t[i]) and re.fullmatch(r'-?\d+(\.\d+)?', t[i + 1]):
                            d.setdefault(t[i], t[i + 1])
                    if 'zi_cut' not in d:
                        continue
                    M = int(t[2])
                    v = int(d.get('l3_cut_zrzi_uncovered', d.get('l3_cut_zr_uncovered', -1)))
                    l3.setdefault(M, []).append(v)
                    if int(d['uncovered']) == 0 and v == 0:
                        settled.add(M)
                m = re.search(r'(?:^|\s)M (\d+) pool \d+ residue 0\b', line)
                if m:
                    res0.add(int(m.group(1)))
            for M in res0:
                if 0 in l3.get(M, []):
                    settled.add(M)
    return [M for M in open565 if M not in settled]


def ledger():
    tot = 0.0
    for fn in glob.glob(os.path.join(RES, 'cpu_*.txt')):
        with open(fn) as fh:
            for line in fh:
                if line.strip() and not line.startswith('#'):
                    tot += float(line.split()[0])
    return tot


def write_queue(out):
    op = reconstruct_open()
    lo = sorted((M for M in op if 448 <= M <= 3499), reverse=True)
    rest = [M for M in range(3499, 447, -1) if M not in set(lo)]
    with open(out, 'w') as fh:
        fh.write('# ms lane 4 queue: %d open part-B M in [448, 3499] (of %d open in all), top down; then the other '
                 '%d M of [448, 3499], top down\n' % (len(lo), len(op), len(rest)))
        fh.write('# open list reconstructed by ms_lane4_drive_claude.reconstruct_open (see note)\n')
        for M in lo:
            fh.write('%d open\n' % M)
        for M in rest:
            fh.write('%d other\n' % M)
    print('queue', len(lo), len(rest), 'open total', len(op))


class PerM(Counter):
    pass


def work(w, qfile, cap, tlim):
    os.makedirs(os.path.join(RES, 'claims'), exist_ok=True)
    q = []
    for line in open(qfile):
        if line.strip() and not line.startswith('#'):
            a, g = line.split()
            q.append((int(a), g))
    spf = list(range(3500 + 1))
    for i in range(2, int(3500 ** 0.5) + 1):
        if spf[i] == i:
            for j in range(i * i, 3501, i):
                if spf[j] == j:
                    spf[j] = i
    t0 = time.process_time()
    cpuf = os.path.join(RES, 'cpu_w%d_%d.txt' % (w, int(time.time())))
    logf = os.path.join(RES, 'log_w%d.txt' % w)
    survf = os.path.join(RES, 'surv_w%d.txt' % w)
    tot = Counter()

    def bump():
        with open(cpuf, 'w') as cf:
            cf.write('%.1f worker %d\n' % (time.process_time() - t0, w))
    with open(logf, 'a') as fh, open(survf, 'a') as sf:
        fh.write('# worker %d start %s cap %.0f tlim %.0f ledger %.1f\n' % (w, time.ctime(), cap, tlim, ledger()))
        for M, g in q:
            if ledger() > cap:
                fh.write('# CAP reached (ledger %.1f) before claiming more\n' % ledger())
                break
            try:
                fd = os.open(os.path.join(RES, 'claims', str(M)), os.O_CREAT | os.O_EXCL | os.O_WRONLY)
                os.write(fd, b'%d\n' % w)
                os.close(fd)
            except FileExistsError:
                continue
            t1 = time.process_time()
            st = Counter()
            out = []
            res = L.check_M(M, spf, st, out, tlim=tlim)
            ts = time.process_time() - t1
            if res == 'NOSTRUCT':
                fh.write('M %d %s NOSTRUCT\n' % (M, g))
                tot['NOSTRUCT'] += 1
                fh.flush()
                bump()
                continue
            kind = res.split()[0]
            # ZV DP on survivors
            hist = Counter()
            t2 = time.process_time()
            for A in out:
                H, stage = NFS.staged(A, M)
                hist[(H, stage)] += 1
                sf.write('SURV %d %s H %d stage %d\n' % (M, ' '.join(map(str, A)), H, stage))
            td = time.process_time() - t2
            bad = sum(c for (H, s), c in hist.items() if H > 9)
            if kind == 'NOSEED':
                verdict = 'MS'
            elif kind == 'DONE':
                verdict = 'MS' if bad == 0 else 'OPEN_ZV'
            else:
                verdict = 'OPEN_' + kind
            tot[verdict] += 1
            fh.write('M %d %s %s | nf2p %d nf02 %d | zv %s | search %.2f dp %.2f | %s\n' % (
                M, g, res, st['leaf_nf2p'], st['leaf_nf02'],
                ','.join('H%d@s%d:%d' % (H, s, c) for (H, s), c in sorted(hist.items())) or '-', ts, td, verdict))
            fh.flush()
            sf.flush()
            bump()
        fh.write('# worker %d end %s totals %s cpu %.1f\n' % (w, time.ctime(), dict(tot), time.process_time() - t0))
    bump()


if __name__ == '__main__':
    if sys.argv[1] == 'queue':
        write_queue(sys.argv[2])
    elif sys.argv[1] == 'open':
        op = reconstruct_open()
        print(len(op))
        print(' '.join(map(str, op)))
    elif sys.argv[1] == 'work':
        work(int(sys.argv[2]), sys.argv[3], float(sys.argv[4]), float(sys.argv[5]))
