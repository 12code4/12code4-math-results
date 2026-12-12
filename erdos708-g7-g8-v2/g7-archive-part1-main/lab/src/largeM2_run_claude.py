#!/usr/bin/env python3
"""largeM2_run_claude.py -- g(7), large-M lane 2 (Claude Opus 5.5 agent, 2026-11-28).  stdlib only.

Resumable, CPU-capped driver for the exhaustive Gamma_2 type runs of Theorem G2 (Entry 193).  The mathematics is
entirely that of src/largeM_types_claude.py (Lemma FL, Lemma TY, run_type, gamma2_types, canonical forms), which is
imported and called unchanged.  Notes: notes/g7-largeM2-2026-11-claude.md.

  enum LO HI                write results/largeM2_claude/types_c{c}.txt for c = LO..HI (exactly c elements with
                            cofactor s >= 2), one canonical type per line, in sorted order
  run C SIGMA1 W NW [CAP]   run every type of types_c{C}.txt with index = W mod NW at floor parameter SIGMA1;
                            chunks of 500 types; after each chunk append one CHUNK line (per-type outcome codes) to
                            run_c{C}_s{SIGMA1}_w{W}of{NW}.log and FAILTYPE lines for every type with a failing leaf.
                            A restart skips the chunks already logged.  The CPU ledger is cpu_*.txt in the results
                            directory (each worker overwrites its own file with its cumulative CPU seconds); the run
                            stops before a chunk when the ledger total reaches CAP seconds (default 9600).
  summary                   aggregate all run logs

Outcome codes per type: '7', '8', '9' = closed at the root of the floor tree with that H; 'B' = closed after floor
branching; 'P' = root cell pruned as unrealizable; 'F' = some realizable leaf has H >= 10 (type fails to close);
'C' = node cap.
"""
import sys, os, time, ast, glob
from collections import Counter

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import largeM_types_claude as T
IMPL = 'original'
if os.environ.get('LARGEM_FAST'):
    import largeM2_fast_claude        # replaces T.kv by the tested, equivalent memoised version
    IMPL = 'fast (largeM2_fast_claude)'

RES = os.path.join(HERE, '..', 'results', 'largeM2_claude')
CHUNK = 500


def ledger_total():
    tot = 0.0
    for fn in glob.glob(os.path.join(RES, 'cpu_*.txt')):
        with open(fn) as fh:
            for line in fh:
                if line.strip() and not line.startswith('#'):
                    tot += float(line.split()[0])
    return tot


def enum(lo, hi):
    t0 = time.process_time()
    types = T.gamma2_types(hi, lo)
    by = {}
    for k, elems in types:
        c = sum(1 for _, s in elems if s >= 2)
        by.setdefault(c, []).append((k, elems))
    for c in range(lo, hi + 1):
        fn = os.path.join(RES, 'types_c%d.txt' % c)
        with open(fn + '.tmp', 'w') as fh:
            fh.write('# Gamma_2 canonical types with exactly %d cofactor elements: %d (largeM_types_claude.gamma2_types)\n'
                     % (c, len(by.get(c, []))))
            for k, elems in by.get(c, []):
                fh.write('%d %r\n' % (k, elems))
        os.replace(fn + '.tmp', fn)
        print('# c = %d: %d types -> %s' % (c, len(by.get(c, [])), fn))
    cpu = time.process_time() - t0
    with open(os.path.join(RES, 'cpu_enum_%d_%d.txt' % (lo, hi)), 'w') as fh:
        fh.write('%.1f enum %d..%d\n' % (cpu, lo, hi))
    print('# enum cpu %.1f s' % cpu)


def load_types(c):
    out = []
    with open(os.path.join(RES, 'types_c%d.txt' % c)) as fh:
        for line in fh:
            if line.startswith('#'):
                continue
            k, rest = line.split(' ', 1)
            out.append((int(k), ast.literal_eval(rest)))
    return out


def run(c, sigma1, w, nw, cap):
    types = load_types(c)
    tag = 'c%d_s%d_w%dof%d' % (c, sigma1, w, nw)
    logf = os.path.join(RES, 'run_%s.log' % tag)
    cpuf = os.path.join(RES, 'cpu_run_%s.txt' % tag)
    done = set()
    cpu_prev = 0.0
    if os.path.exists(logf):
        with open(logf) as fh:
            for line in fh:
                if line.startswith('CHUNK'):
                    done.add(int(line.split()[1]))
    if os.path.exists(cpuf):
        with open(cpuf) as fh:
            cpu_prev = float(fh.read().split()[0])
    mine = list(range(w, len(types), nw))
    chunks = [mine[i:i + CHUNK] for i in range(0, len(mine), CHUNK)]
    t0 = time.process_time()
    with open(logf, 'a') as log:
        if not done:
            log.write('# %s: %d types of c = %d (indices = %d mod %d), sigma1 = %d, M1 = %d\n' % (
                tag, len(mine), c, w, nw, sigma1, 7 * sigma1 * sigma1))
        log.write('# invocation: implementation %s, %d chunks already done\n' % (IMPL, len(done)))
        log.flush()
        for ch in chunks:
            if ch[0] in done:
                continue
            tot = ledger_total()
            if tot >= cap:
                log.write('# STOP: CPU ledger %.0f s >= cap %.0f s\n' % (tot, cap))
                print('STOP cap', tot)
                return
            a = time.process_time()
            codes = []
            for i in ch:
                k, elems = types[i]
                before = Counter(T.STATS)
                leaves = []
                try:
                    nodes, fails = T.run_type(k, list(elems), sigma1, leaves)
                except RuntimeError:
                    codes.append('C')
                    log.write('CAPTYPE %d %d %r\n' % (i, k, elems))
                    continue
                if fails:
                    codes.append('F')
                    log.write('FAILTYPE %d %d %r leaves %d first %r\n' % (i, k, elems, len(fails),
                                                                         sorted(fails[0].items())))
                elif nodes == 1:
                    d = Counter(T.STATS)
                    d.subtract(before)
                    if d['pruned_infeasible'] == 1:
                        codes.append('P')
                    else:
                        h = [v for v in (7, 8, 9) if d['closed_H%d' % v] == 1]
                        codes.append(str(h[0]) if len(h) == 1 else '?')
                else:
                    codes.append('B')
            b = time.process_time()
            log.write('CHUNK %d %d %.2f %s\n' % (ch[0], len(ch), b - a, ''.join(codes)))
            log.flush()
            with open(cpuf, 'w') as fh:
                fh.write('%.1f %s\n' % (cpu_prev + (b - t0), tag))
        log.write('# DONE %s stats(this invocation) %s\n' % (tag, dict(sorted(T.STATS.items()))))
    print('DONE', tag)


def outcome(k, elems, sigma1):
    before = Counter(T.STATS)
    try:
        nodes, fails = T.run_type(k, list(elems), sigma1, [])
    except RuntimeError:
        return 'C'
    if fails:
        return 'F'
    if nodes > 1:
        return 'B'
    d = Counter(T.STATS)
    d.subtract(before)
    if d['pruned_infeasible'] == 1:
        return 'P'
    h = [v for v in (7, 8, 9) if d['closed_H%d' % v] == 1]
    return str(h[0]) if len(h) == 1 else '?'


def verify(c, sigma1, reftag):
    """recompute every type of types_c{c} with the current implementation and compare its outcome code with the
    reference log run_{reftag}.log (made with the original implementation)"""
    types = load_types(c)
    ref = {}
    with open(os.path.join(RES, 'run_%s.log' % reftag)) as fh:
        for line in fh:
            if line.startswith('CHUNK'):
                _, i0, n, cpu, codes = line.split()
                # chunk of indices i0, i0 + nw, ...; reftag ends in w{W}of{NW}
                nw = int(reftag.rsplit('of', 1)[1])
                for t, ch in enumerate(codes):
                    ref[int(i0) + t * nw] = ch
    t0 = time.process_time()
    bad = 0
    cnt = Counter()
    for i in sorted(ref):
        k, elems = types[i]
        o = outcome(k, elems, sigma1)
        cnt[o] += 1
        if o != ref[i]:
            bad += 1
            print('MISMATCH', i, k, elems, 'ref', ref[i], 'now', o)
    cpu = time.process_time() - t0
    with open(os.path.join(RES, 'cpu_verify_%s.txt' % reftag), 'w') as fh:
        fh.write('%.1f verify %s\n' % (cpu, reftag))
    msg = '# verify %s with %s: %d types, mismatches %d, codes %s, cpu %.1f s' % (
        reftag, IMPL, len(ref), bad, dict(sorted(cnt.items())), cpu)
    with open(os.path.join(RES, 'verify_%s.txt' % reftag), 'w') as fh:
        fh.write(msg + '\n')
    print(msg)


def summary():
    agg = {}
    for fn in sorted(glob.glob(os.path.join(RES, 'run_*.log'))):
        tag = os.path.basename(fn)[4:-4]
        c, s = tag.split('_')[0], tag.split('_')[1]
        key = (c, s)
        st = agg.setdefault(key, Counter())
        idx = set()
        with open(fn) as fh:
            for line in fh:
                if line.startswith('CHUNK'):
                    _, i0, n, cpu, codes = line.split()
                    st['cpu'] += float(cpu)
                    st.update(codes)
                    st['types'] += len(codes)
                elif line.startswith('FAILTYPE'):
                    st['failtypes'] += 1
    for key in sorted(agg):
        st = agg[key]
        print(key, dict(sorted(st.items())))
    print('# ledger total %.0f s' % ledger_total())


if __name__ == '__main__':
    m = sys.argv[1]
    if m == 'enum':
        enum(int(sys.argv[2]), int(sys.argv[3]))
    elif m == 'run':
        run(int(sys.argv[2]), int(sys.argv[3]), int(sys.argv[4]), int(sys.argv[5]),
            float(sys.argv[6]) if len(sys.argv) > 6 else 9600.0)
    elif m == 'verify':
        verify(int(sys.argv[2]), int(sys.argv[3]), sys.argv[4])
    elif m == 'summary':
        summary()
