#!/usr/bin/env python3
"""r49_sigma8_claude.py -- referee R49 of the sigma1 = 8 extension in Entry 198 (Claude Opus 5.5 agent, 2026-11-28).
stdlib only.  Notes: notes/r49_sigma8_referee_claude.md.

Re-decides Gamma_2 types at floor parameter SIGMA1 with the LANE's type DP (src/largeM_types_claude.py: run_type,
staged, dp, cost_v, kap_zk, floorM; kv from src/largeM2_fast_claude.py), not with R47's C code, and compares with
R47's per-type output results/r47_claude/typedp_s8_all.txt.gz.  LARGEM_NOREAL=1 is forced (no realizability
pruning), so a type 'closes' only through the ZV DP at the root floor vector, exactly the claim being refereed.

Every mode keeps a CPU ledger in OUTDIR (cpu_<tag>.txt: cumulative process CPU of that invocation series) and
stops before a unit of work once the sum of all ledger files reaches CAP core-seconds.  WALL is a wall-clock limit
per invocation (seconds); runs are resumable.

  run W NW SIGMA1 CAP WALL LISTDIR OUTDIR [nomemo]
        all types, c = 0..7, indices = W mod NW, chunks of 1000; with the exact memo of r49_kvmemo_claude unless
        'nomemo'.  Log run_s{S}_w{W}of{NW}.log: 'CHUNK c i0 n cpu codes stages' (code 7/8/9 = closed at the root
        with that H, B = closed after floor branching, F = failing leaf, C = node cap; stage = number of peel sizes
        used at the closing stage, '-' if not closed at the root), FAILTYPE lines.
  cmp NW SIGMA1 OUTDIR R47GZ       coverage + type-by-type comparison with R47
  memotest N SEED SIGMA1 CAP LISTDIR OUTDIR    N random types (c = 3..7): lane fast kv vs memo, every kv call
        cross-checked (R49_KVCHECK)
  orig N SEED SIGMA1 CAP WALL LISTDIR OUTDIR   original kv (no fast module, no memo) on N types spread over c = 3..7
        (N/5 uniform per c) plus up to N/25 per c that needed pair peels in the run logs; compared with the run logs
"""
import sys, os, time, glob, re, random, gzip, ast
from collections import Counter

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
os.environ['LARGEM_NOREAL'] = '1'
NTYPES = {0: 2, 1: 55, 2: 1030, 3: 12815, 4: 86790, 5: 303002, 6: 500385, 7: 316075}
CHUNK = 1000
INT = re.compile(r'-?\d+')


def ledger_total(outdir):
    tot = 0.0
    for fn in glob.glob(os.path.join(outdir, 'cpu_*.txt')):
        with open(fn) as fh:
            for line in fh:
                if line.strip() and not line.startswith('#'):
                    tot += float(line.split()[0])
    return tot


class Ledger:
    def __init__(self, outdir, tag):
        self.fn = os.path.join(outdir, 'cpu_%s.txt' % tag)
        self.prev = 0.0
        if os.path.exists(self.fn):
            with open(self.fn) as fh:
                self.prev = float(fh.read().split()[0])
        self.t0 = time.process_time()
        self.outdir = outdir
        self.tag = tag

    def write(self):
        with open(self.fn, 'w') as fh:
            fh.write('%.1f %s\n' % (self.prev + time.process_time() - self.t0, self.tag))

    def over(self, cap):
        self.write()
        return ledger_total(self.outdir) >= cap


def load_types(listdir, c):
    """parse types_c{c}.txt ('k ((slot, s), ...)'); the fast integer parse is checked against ast on every 997th
    line"""
    out = []
    with open(os.path.join(listdir, 'types_c%d.txt' % c)) as fh:
        for n, line in enumerate(fh):
            if line.startswith('#'):
                continue
            k, rest = line.split(' ', 1)
            v = list(map(int, INT.findall(rest)))
            assert len(v) == 21
            el = tuple(((v[3 * t], v[3 * t + 1]), v[3 * t + 2]) for t in range(7))
            if n % 997 == 1:
                assert el == ast.literal_eval(rest), line
            out.append((int(k), el))
    assert len(out) == NTYPES[c], (c, len(out))
    return out


def outcome(T, k, elems, sigma1):
    """the lane's outcome code (largeM2_run_claude.outcome) plus the closing stage"""
    before = Counter(T.STATS)
    try:
        nodes, fails = T.run_type(k, list(elems), sigma1, [])
    except RuntimeError:
        return 'C', '-'
    if fails:
        return 'F', '-'
    if nodes > 1:
        return 'B', '-'
    d = Counter(T.STATS)
    d.subtract(before)
    if d['pruned_infeasible']:
        return 'P', '-'
    h = [v for v in (7, 8, 9) if d['closed_H%d' % v] == 1]
    s = [v for v in (0, 1, 2, 3) if d['stage_%d' % v] == 1]
    return (str(h[0]) if len(h) == 1 else '?'), (str(s[0]) if len(s) == 1 else '?')


def import_lane(memo):
    import largeM_types_claude as T
    import largeM2_fast_claude          # replaces T.kv by the lane's memoised, tested equivalent
    if memo:
        import r49_kvmemo_claude        # exact cross-type memo on top (see its docstring)
    return T


def mode_run(w, nw, sigma1, cap, wall, listdir, outdir, memo):
    T = import_lane(memo)
    tag = 's%d_w%dof%d' % (sigma1, w, nw)
    logf = os.path.join(outdir, 'run_%s.log' % tag)
    led = Ledger(outdir, 'run_' + tag)
    done = set()
    if os.path.exists(logf):
        with open(logf) as fh:
            for line in fh:
                if line.startswith('CHUNK'):
                    _, c, i0 = line.split()[:3]
                    done.add((int(c), int(i0)))
    wt0 = time.time()
    with open(logf, 'a') as log:
        log.write('# invocation: lane fast kv%s, sigma1 = %d, LARGEM_NOREAL = 1, %d chunks done, pid %d\n'
                  % (' + r49 exact memo' if memo else '', sigma1, len(done), os.getpid()))
        log.flush()
        for c in range(8):
            mine = list(range(w, NTYPES[c], nw))
            chunks = [mine[i:i + CHUNK] for i in range(0, len(mine), CHUNK)]
            if all((c, ch[0]) in done for ch in chunks):
                continue
            types = load_types(listdir, c)
            for ch in chunks:
                if (c, ch[0]) in done:
                    continue
                if led.over(cap):
                    log.write('# STOP: ledger %.0f >= cap %.0f\n' % (ledger_total(outdir), cap))
                    print('STOP cap')
                    return
                if time.time() - wt0 > wall:
                    log.write('# STOP: wall limit %d s\n' % wall)
                    print('STOP wall')
                    return
                a = time.process_time()
                codes, stages = [], []
                for i in ch:
                    k, el = types[i]
                    o, s = outcome(T, k, el, sigma1)
                    codes.append(o)
                    stages.append(s)
                    if o not in '789':
                        log.write('FAILTYPE c %d idx %d k %d %r code %s\n' % (c, i, k, el, o))
                log.write('CHUNK %d %d %d %.2f %s %s\n' % (c, ch[0], len(ch), time.process_time() - a,
                                                          ''.join(codes), ''.join(stages)))
                log.flush()
            del types
        led.write()
        log.write('# DONE %s stats %s\n' % (tag, dict(sorted(T.STATS.items()))))
    print('DONE', tag)


def parse_runs(nw, sigma1, outdir):
    res = {}
    dup = 0
    for fn in sorted(glob.glob(os.path.join(outdir, 'run_s%d_w*of%d.log' % (sigma1, nw)))):
        with open(fn) as fh:
            for line in fh:
                if line.startswith('CHUNK'):
                    _, c, i0, n, cpu, codes, stages = line.split()
                    c, i0, n = int(c), int(i0), int(n)
                    assert len(codes) == n == len(stages)
                    for t in range(n):
                        key = (c, i0 + t * nw)
                        if key in res:
                            dup += 1
                        res[key] = (codes[t], stages[t])
    return res, dup


def parse_r47(gz):
    out = {}
    c = 0
    with gzip.open(gz, 'rt') as fh:
        for line in fh:
            if line.startswith('#'):
                assert 'SUMMARY types %d ' % NTYPES[c] in line, line
                c += 1
                continue
            i, code, h, st = line.split()
            out[(c, int(i))] = (code, h, st)
    assert c == 8
    return out


def mode_cmp(nw, sigma1, outdir, gz):
    res, dup = parse_runs(nw, sigma1, outdir)
    r47 = parse_r47(gz)
    st = Counter()
    lines = []
    for c in range(8):
        n = NTYPES[c]
        have = [i for i in range(n) if (c, i) in res]
        extra = [k for k in res if k[0] == c and not 0 <= k[1] < n]
        hist = Counter()
        mism = 0
        for i in have:
            code, stg = res[(c, i)]
            rc, rh, rs = r47[(c, i)]
            hist[code + ':' + stg] += 1
            if rc == 'R':
                ok = code in 'BF' and rs == '4'
            else:
                ok = code == rc and stg == rs and (rh == rc if rs == '0' else int(rh) >= 10)   # r47's H column is the stage-0 value
            if not ok:
                mism += 1
                if mism <= 20:
                    lines.append('MISMATCH c %d idx %d lane %s/%s r47 %s/%s/%s' % (c, i, code, stg, rc, rh, rs))
        st['types'] += len(have)
        st['mismatch'] += mism
        lines.append('c %d: %d of %d types (missing %d, out of range %d), mismatches %d, lane code:stage %s'
                     % (c, len(have), n, n - len(have), len(extra), mism, dict(sorted(hist.items()))))
    lines.append('# total: %d types, duplicates %d, mismatches %d' % (st['types'], dup, st['mismatch']))
    for l in lines:
        print(l)


def pick_sample(n, seed, cs=(3, 4, 5, 6, 7)):
    rng = random.Random(seed)
    per = n // len(cs)
    return {c: sorted(rng.sample(range(NTYPES[c]), per)) for c in cs}


def mode_memotest(n, seed, sigma1, cap, listdir, outdir):
    """same types decided twice in this process: first by the lane (fast kv, lru cleared per oracle), then by the
    memo with every hit re-checked against the lane's raw kv"""
    import largeM_types_claude as T
    import largeM2_fast_claude as F
    led = Ledger(outdir, 'memotest_%d' % seed)
    samp = pick_sample(n, seed)
    ref = {}
    for c, idx in samp.items():
        types = load_types(listdir, c)
        for i in idx:
            ref[(c, i)] = types[i]
    lane = {}
    for key in sorted(ref):
        lane[key] = outcome(T, ref[key][0], ref[key][1], sigma1)
    if led.over(cap):
        print('STOP cap')
        return
    os.environ['R49_KVCHECK'] = '1'
    import r49_kvmemo_claude as KM
    KM.CHECK = True
    st = Counter()
    for key in sorted(ref):
        o = outcome(T, ref[key][0], ref[key][1], sigma1)
        st['n'] += 1
        st['eq' if o == lane[key] else 'MISMATCH'] += 1
    led.write()
    msg = '# memotest seed %d sigma1 %d: %s; memo calls %s; lane codes %s' % (
        seed, sigma1, dict(sorted(st.items())), dict(KM.STAT), dict(sorted(Counter(v[0] + ':' + v[1] for v in lane.values()).items())))
    print(msg)
    with open(os.path.join(outdir, 'memotest_%d.txt' % seed), 'w') as fh:
        fh.write(msg + '\n')


def mode_orig(n, seed, sigma1, cap, wall, listdir, outdir):
    """original Entry 193 kv (src/largeM_types_claude.py unchanged, no fast module, no memo)"""
    import largeM_types_claude as T
    assert T.kv.__module__ == 'largeM_types_claude'
    led = Ledger(outdir, 'orig_%d' % seed)
    res, _ = parse_runs(2, sigma1, outdir)
    samp = pick_sample(n, seed)
    rng = random.Random(seed + 1)
    for c in samp:                    # plus up to n/25 types per c that needed pair peels in the run logs
        peel = sorted(i for (cc, i), (o, s) in res.items() if cc == c and s not in '0-')
        extra = rng.sample(peel, min(len(peel), n // 25))
        samp[c] = sorted(set(samp[c]) | set(extra))
    outf = os.path.join(outdir, 'orig_s%d_seed%d.txt' % (sigma1, seed))
    done = set()
    if os.path.exists(outf):
        with open(outf) as fh:
            for line in fh:
                if not line.startswith('#'):
                    w = line.split()
                    done.add((int(w[0]), int(w[1])))
    wt0 = time.time()
    st = Counter()
    with open(outf, 'a') as fo:
        for c, idx in samp.items():
            types = load_types(listdir, c)
            for t, i in enumerate(idx):
                if (c, i) in done:
                    continue
                if t % 50 == 0:
                    if led.over(cap) or time.time() - wt0 > wall:
                        print('STOP')
                        return
                o = outcome(T, types[i][0], types[i][1], sigma1)
                r = res.get((c, i))
                fo.write('%d %d %s %s %s %s\n' % (c, i, o[0], o[1], r[0] if r else '?', r[1] if r else '?'))
            fo.flush()
    led.write()
    print('DONE orig')


if __name__ == '__main__':
    m = sys.argv[1]
    a = sys.argv[2:]
    if m == 'run':
        mode_run(int(a[0]), int(a[1]), int(a[2]), float(a[3]), float(a[4]), a[5], a[6], not (len(a) > 7 and a[7] == 'nomemo'))
    elif m == 'cmp':
        mode_cmp(int(a[0]), int(a[1]), a[2], a[3])
    elif m == 'memotest':
        mode_memotest(int(a[0]), int(a[1]), int(a[2]), float(a[3]), a[4], a[5])
    elif m == 'orig':
        mode_orig(int(a[0]), int(a[1]), int(a[2]), float(a[3]), float(a[4]), a[5], a[6])
