"""Frontier certifier with attached capped pieces (notes/g7-cheapcores-2026-11-claude.md, Lemma AP,
Theorem F3).  Extends src/g7f_front2.py (Theorem F2); the fine frontier, the core cache and the
stage-2 decider are the same.

  python3 src/g7f_front3.py run MLO MHI OUTPREFIX [--PF 23] [--sched TOKENS] [--T 9] [--cap NODES]
                                [--deadline SEC] [--hard SEC] [--seed-cert PREFIX ...] [--qlog FILE]
                                [--win g7f_window2] [--refl] [--part K/N] [--id-base B]
     --id-base B: new K ids from [B, B + 10^6) (parallel runs that seed each other's files).
     --win/--refl: stage-2 binary (g7f_window2 = same decisions, faster) and Lemma RF in it.
     --part K/N: only the composite M of [MLO, MHI] with index = K mod N (to split over processes);
     M already closed in OUTPREFIX.log.txt are skipped (restart after a chunk).
     --only M1,M2,..: only these M (in this order; overrides --part).
     --qmemo FILE (repeatable; the --qlog file is always read too): query logs of earlier runs.  A
          logged CAP (at cap = nodes - 1) or FAIL of (M, core, t) is not asked again at the same M
          with a cap <= the logged one, resp. feeds the FAIL inference as this run's own FAILs do.
          Skips only, so soundness is unaffected (notes/g7-close119-2026-11-claude.md, Section 2).
     The --hard limit also stops a stage-2 query in flight (the process is killed, nothing is
     written for it), so a chunk never overruns its limit.  An aborted chunk exits with status 3
     (status 1: some point BAD; 0: every M asked for was closed or the soft --deadline stopped it).
     Decider provenance (lane L24a, notes/l24_cheap125_m2_claude.md): every invocation writes
     "# DECIDER sha256=<sha256 of the built binary> binary=<name> flags=<flags>" at the top of its
     section of the --qlog file and in the .log.txt header.  A memo entry is used only when the
     nearest "# DECIDER" line above it in its file equals the current decider's; entries of a log
     written before this header existed (no "# DECIDER" line above them) are ignored unless
     --qmemo-legacy is given, which restores the old behaviour (they are then taken as coming
     from the current decider; completeness only, Remark SK).
     The decider's echo "D M p e ..." is compared with the query; a mismatch, or a closed output,
     stops the run with an error.  A K id that occurs twice with different content, in one file
     or across the files read, is an error (load() and the seed merge).
  python3 src/g7f_front3.py --check OUTPREFIX MLO MHI [--PF 23] [--seed-cert PREFIX ...]

Schedule tokens (comma separated), in order: P0[a][c[=NODES]]
  P0      level: core = primes < P0, the other units are free W' pieces (Theorem F2);
  a       attached pieces (Lemma AP): a known large unit p in [P0, PF) is paired with a product m of
          core units, the piece p*m taking capped place j (needs (t + j) * p * m <= M), which removes
          m from the core at no cost;
  c       stage 2 with a node cap (CAP = left open); "=NODES" overrides --cap for this level;
          "=NODES/TMIN:NODES2[/TMIN2:NODES3]" uses cap NODES2 for queries with t >= TMIN, etc.
          (the per-t cap lever of notes/g7-close119-2026-11-claude.md; scheduling only).
The last token is the last level: there, layers are peeled until every requirement is resolved or
FAILed; at earlier levels only the Pareto-maximal open requirements are queried.

Certificates (append mode; compatible with g7f_front2 / g7f_strip2 K lines):
  "K id M0 t p e ..."                 stage-2 OK: H_M0(core) <= t
  "F M id P0 f_1 .. f_r k"            fine point certified at level P0 without pieces (Theorem F2)
  "G M id P0 f_1 .. f_r k | p m ..."  fine point certified at level P0 with pieces p_j * m_j
                                      in capped places j = 1, 2, ... (Lemma AP / Theorem F3)
--check recomputes every frontier from scratch and verifies by integer arithmetic only:
  core' = c_P0(f) - sum_j units(m_j) >= 0 (m_j made of primes < P0), core' <= K core, M0 <= M,
  each p_j prime in [P0, PF), multiplicity of p among the p_j <= f_p, (t + j) * p_j * m_j <= M with
  t the K line's t (t = 0 for the empty core, id -1), and t + kappa_P0(f) <= T.
"""
import sys, os, time, collections
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import g7f_core
import g7f_front2 as f2
import g7f_strip2 as s2
import g7f_lcm as g

STOP_AT = f2.STOP_AT
IDW = 10 ** 6
cache_ids = set()   # every K id loaded or allocated in this process
ID = [None, None]   # next K id to allocate when --id-base is given (disjoint id ranges for parallel runs)
Deadline = f2.Deadline


def parse_sched(s, default_cap):
    """-> list of (P0, att, cap) with cap None (uncapped) or a tuple ((tmin, nodes), ...) sorted by
    tmin, the first with tmin = 0: a query with budget t gets the cap of the last entry with
    tmin <= t."""
    out = []
    for tok in s.split(','):
        cap = None
        if '=' in tok:
            tok, c = tok.split('=')
            parts = c.split('/')
            cap = [(0, int(parts[0]))]
            for q in parts[1:]:
                a, b = q.split(':')
                cap.append((int(a), int(b)))
            cap = tuple(sorted(cap))
        P0 = int(''.join(ch for ch in tok if ch.isdigit()))
        att = 'a' in tok
        capped = 'c' in tok
        if capped and cap is None:
            cap = ((0, default_cap),)
        out.append((P0, att, cap if capped else None))
    return out


def cap_of(cap, t):
    if cap is None:
        return None
    c = None
    for tmin, n in cap:
        if tmin <= t:
            c = n
    return c


def cap_str(cap):
    if not cap:
        return ''
    return '=' + '/'.join(('%d' % n) if i == 0 else ('%d:%d' % (tm, n)) for i, (tm, n) in enumerate(cap))


def tok_name(P0, att, cap):
    return '%d%s%s' % (P0, 'a' if att else '', 'c' if cap else '')


def units(m):
    return collections.Counter(g7f_core.plist(m))


def attach(core, large, t, M):
    """Greedy plan of Lemma AP.  core: dict p -> e (primes < P0); large: sorted list of known large
    units (primes in [P0, PF), with multiplicity); t: the core budget (T - kappa).
    Returns (core', pieces) with pieces = [(p_j, m_j)] for places j = 1, 2, ...; m_j >= 2 made of
    core units; (t + j) * p_j * m_j <= M."""
    if t < 0 or not large or not core:
        return dict(core), ()
    rem = dict(core)
    L = list(large)
    pieces = []
    j = 0
    while L:
        j += 1
        cap = M // (t + j)
        p = L[0]
        lim = cap // p
        if lim < 2:
            break
        best = None
        for m in range(2, lim + 1):
            u = units(m)
            if all(rem.get(q, 0) >= e for q, e in u.items()):
                key = (sum(u.values()), m)
                if best is None or key > best[0]:
                    best = (key, m, u)
        if best is None:
            break
        _, m, u = best
        for q, e in u.items():
            rem[q] -= e
            if rem[q] == 0:
                del rem[q]
        pieces.append((p, m))
        L.pop(0)
        if not rem:
            break
    return rem, tuple(pieces)


def requirement(f, small, P0, PF, att, M, T):
    core, k = f2.proj(f, small, P0)
    if not att:
        return core, k, ()
    large = []
    for p, e in zip(small, f[:-1]):
        if p >= P0:
            large += [p] * e
    core2, pieces = attach(core, sorted(large), T - k, M)
    return core2, k, pieces


def certify_M(M, PF, sched, T, dec, cache, fc, fl, pool=None, l2=True, qlog=None, memo=None):
    """sched: list of (P0, att, cap or None); a bare int cap is accepted too (old callers).
    pool / l2 for the soundness tests only.  memo: QMemo of earlier CAP/FAIL outcomes (skips only)."""
    sched = [(P0, att, ((0, cap),) if isinstance(cap, int) else cap) for P0, att, cap in sched]
    t0 = time.time()
    small, pool, F = f2.fine_frontier(M, PF, pool=pool, l2=l2)
    t1 = time.time()
    stats = collections.Counter()
    nodes = 0
    todo = list(F)
    lines = []
    fails = collections.defaultdict(list)    # t -> gvecs c with a FAIL "H_M(c) > t" at this M
    capped_q = {}                             # (core, t) -> largest node cap that was hit at this M
    if memo is not None:
        for t, cs in memo.fails.get(M, {}).items():
            fails[t].extend(s2.gvec(dict(c)) for c in cs)
        capped_q.update(memo.capped.get(M, {}))
        stats['memo_FAIL'] = sum(len(v) for v in memo.fails.get(M, {}).values())
        stats['memo_CAP'] = len(memo.capped.get(M, {}))
    for li, (P0, att, cap) in enumerate(sched):
        if not todo:
            break
        reqs = {}
        for f in todo:
            core, k, pieces = requirement(f, small, P0, PF, att, M, T)
            key = tuple(sorted(core.items())), k
            reqs.setdefault(key, []).append((f, pieces))
        keys = list(reqs)
        pr = [p for p in small if p < P0]
        kv = [tuple(dict(c).get(p, 0) for p in pr) + (k,) for c, k in keys]
        last = li == len(sched) - 1
        tag = tok_name(P0, att, cap)
        res_of = {}
        openi = []
        for i, (cs, k) in enumerate(keys):
            t = T - k
            if not cs:
                if k <= T:
                    res_of[i] = -1          # empty core: H(1) = 0 (Lemma PD / AP with C = 1, t = 0)
                continue
            if t < 1:
                continue
            cid = cache.find(dict(cs), t, M)
            if cid is not None:
                res_of[i] = cid
            else:
                openi.append(i)
        tried = set()
        layer_no = 0
        while openi and (last or layer_no < 1):
            layer_no += 1
            cand = [i for i in openi if i not in tried]
            if not cand:
                break
            mx = set(f2.pareto([kv[i] for i in cand]))
            layer = sorted([i for i in cand if kv[i] in mx], key=lambda i: (T - keys[i][1], -sum(kv[i][:-1])))
            new_ok = []
            for i in layer:
                tried.add(i)
                core = dict(keys[i][0])
                t = T - keys[i][1]
                c = s2.gvec(core)
                if any(t >= t2 and np.all(c2 >= c) for c2, t2, _ in new_ok):
                    continue
                if any(fails[tt] and np.any(np.all(c >= np.stack(fails[tt]), axis=1)) for tt in range(t, T + 1)):
                    stats['infFAIL_' + tag] += 1
                    continue
                qk = (keys[i][0], t)
                capt = cap_of(cap, t)
                if capt is not None and capped_q.get(qk, 0) >= capt:
                    continue                # already hit a node cap at least this large at this M
                if time.time() > STOP_AT[0]:
                    raise Deadline()
                tq = time.time()
                r, nd = dec.ok(M, core, t, capt)
                nodes += nd
                stats['q%s_%s' % (tag, r)] += 1
                if qlog:
                    qlog.write('%d %s %d %s %d %.3f %s\n' % (M, tag, t, r, nd, time.time() - tq, s2.fmt(core)))
                    qlog.flush()
                if r == 'CAP':
                    capped_q[qk] = max(capped_q.get(qk, 0), capt)
                if r == 'OK':
                    cid = ID[0] if ID[0] is not None else cache.n
                    if ID[0] is not None:
                        assert ID[0] < ID[1] and cid not in cache_ids, cid
                        ID[0] += 1
                    cache_ids.add(cid)
                    cache.add(cid, M, t, core)
                    fc.write('K %d %d %d %s\n' % (cid, M, t, s2.fmt(core)))
                    fc.flush()
                    new_ok.append((c, t, cid))
                elif r == 'FAIL':
                    fails[t].append(c)
            if new_ok:
                NC = np.stack([x[0] for x in new_ok])
                NT = np.array([x[1] for x in new_ok])
                rest = []
                for i in openi:
                    c = s2.gvec(dict(keys[i][0]))
                    hit = np.nonzero(np.all(NC >= c, axis=1) & (NT <= T - keys[i][1]))[0]
                    if len(hit):
                        res_of[i] = new_ok[hit[0]][2]
                    else:
                        rest.append(i)
                openi = rest
        nxt = []
        for i in range(len(keys)):
            if i not in res_of:
                nxt.extend(f for f, _ in reqs[keys[i]])
                continue
            for f, pieces in reqs[keys[i]]:
                if pieces:
                    lines.append('G %d %d %d %s | %s' % (M, res_of[i], P0, ' '.join(map(str, f)),
                                                         ' '.join('%d %d' % pm for pm in pieces)))
                    stats['att_' + tag] += 1
                else:
                    lines.append('F %d %d %d %s' % (M, res_of[i], P0, ' '.join(map(str, f))))
            stats['cert_' + tag] += len(reqs[keys[i]])
        todo = nxt
    t2 = time.time()
    for L in lines:
        fc.write(L + '\n')
    fc.flush()
    fl.write('M %d PF %d pool %d fine %d bad %d nodes %d %s front %.1f query %.1f wall %.1f\n' % (
        M, PF, len(pool), len(F), len(todo), nodes, ' '.join('%s %d' % kv for kv in sorted(stats.items())),
        t1 - t0, t2 - t1, t2 - t0))
    for f in todo:
        fl.write('BAD %d %s\n' % (M, ' '.join(map(str, f))))
    fl.flush()
    return not todo


def load(prefix):
    """K lines and F/G lines; F lines are G lines without pieces."""
    K, Fl = {}, collections.defaultdict(list)
    if os.path.exists(prefix + '.cert.txt'):
        for line in open(prefix + '.cert.txt'):
            t = line.split()
            if not t or not line.endswith('\n'):
                continue                    # a last line still being written by a parallel run
            if t[0] == 'K':
                cid = int(t[1])
                v = (int(t[2]), int(t[3]), {int(t[i]): int(t[i + 1]) for i in range(4, len(t), 2)})
                if cid in K and K[cid] != v:
                    raise ValueError('conflicting duplicate K id %d in %s.cert.txt: %r vs %r' % (cid, prefix, K[cid], v))
                K[cid] = v
            elif t[0] == 'F':
                Fl[int(t[1])].append((int(t[2]), int(t[3]), tuple(int(x) for x in t[4:]), ()))
            elif t[0] == 'G':
                b = t.index('|')
                pcs = tuple((int(t[i]), int(t[i + 1])) for i in range(b + 1, len(t), 2))
                Fl[int(t[1])].append((int(t[2]), int(t[3]), tuple(int(x) for x in t[4:b]), pcs))
    return K, Fl


def valid_line(M, PF, T, small, K, cid, P0, f, pieces):
    """integer-arithmetic check of one F/G line against fine point f (Theorem F3)."""
    if not (g7f_core.isprime(P0) and P0 <= PF):
        return False
    core, kappa = f2.proj(f, small, P0)
    core = dict(core)
    fp = dict(zip(small, f[:-1]))
    if cid == -1:
        M0, t, kc = 0, 0, {}
    else:
        if cid not in K:
            return False
        M0, t, kc = K[cid]
    if M0 > M or t + kappa > T:
        return False
    used = collections.Counter()
    for j, (p, m) in enumerate(pieces, 1):
        if not (g7f_core.isprime(p) and P0 <= p < PF) or m < 1:
            return False
        used[p] += 1
        if used[p] > fp.get(p, 0):
            return False
        if (t + j) * p * m > M:
            return False
        for q, e in units(m).items():
            if q >= P0:
                return False
            core[q] = core.get(q, 0) - e
    if any(e < 0 for e in core.values()):
        return False
    return all(kc.get(q, 0) >= e for q, e in core.items() if e > 0)


def check(prefix, Mlo, Mhi, PF, T=9, seeds=()):
    K, Fl = load(prefix)
    for sd in seeds:
        K2, _ = load(sd)
        for cid, v in K2.items():
            if cid in K and K[cid] != v:
                raise ValueError('conflicting duplicate K id %d between %s and %s' % (cid, prefix, sd))
            K[cid] = v
    allok = True
    for M in range(Mlo, Mhi + 1):
        if not f2.is_composite(M):
            continue
        small, pool, F = f2.fine_frontier(M, PF)
        Fs = set(F)
        cert = set()
        bad = 0
        for cid, P0, f, pieces in Fl.get(M, []):
            if f in Fs and valid_line(M, PF, T, small, K, cid, P0, f, pieces):
                cert.add(f)
            else:
                bad += 1
        unc = sum(1 for f in F if f not in cert)
        ng = sum(1 for x in Fl.get(M, []) if x[3])
        print('M %d fine %d lines %d (with pieces %d) invalid %d uncovered %d' % (
            M, len(F), len(Fl.get(M, [])), ng, bad, unc), flush=True)
        allok &= unc == 0 and bad == 0
    print('verdict', 'ALL CERTIFIED' if allok else 'NOT CERTIFIED')
    return allok


DEC_TAG = '# DECIDER '


def decider_sig(binary, extra=()):
    """'sha256=<hex of the built binary> binary=<basename> flags=<flags or ->' (provenance of a
    query log; the node cap is not part of it: a CAP line carries its cap as nodes - 1)."""
    import hashlib
    path = os.path.join(f2.HERE, binary)
    with open(path, 'rb') as fh:
        h = hashlib.sha256(fh.read()).hexdigest()
    return 'sha256=%s binary=%s flags=%s' % (h, os.path.basename(binary), ','.join(extra) or '-')


class QMemo:
    """CAP and FAIL outcomes of earlier runs, read from query logs ("M tag t res nodes sec core..."):
    a CAP line records cap = nodes - 1 (the decider stops at nodes = cap + 1).  Used to skip
    queries only.
    sig: the current decider_sig.  A record is used only if the nearest "# DECIDER" line above it
    in its file equals sig; a record with no such line above it (a log from before the header) is
    used only if legacy is true.  sig None (library callers, the old tests): every record is used,
    as before.  Counts: n (used), n_legacy_ignored, n_other_ignored."""
    def __init__(self, files=(), sig=None, legacy=False):
        import gzip
        self.fails = collections.defaultdict(lambda: collections.defaultdict(set))
        self.capped = collections.defaultdict(dict)
        self.n = 0
        self.n_legacy_ignored = 0
        self.n_other_ignored = 0
        for fn in files:
            if not os.path.exists(fn):
                continue
            op = gzip.open if fn.endswith('.gz') else open
            with op(fn, 'rt') as fh:
                cur = None                      # decider of the current section of this file
                for line in fh:
                    if line.startswith(DEC_TAG) and line.endswith('\n'):
                        cur = line[len(DEC_TAG):].strip()
                        continue
                    t = line.split()
                    if len(t) < 6 or not line.endswith('\n') or not t[0].isdigit():
                        continue                # header / comment lines, a line still being written
                    if t[3] not in ('FAIL', 'CAP'):
                        continue
                    if sig is not None:
                        if cur is None and not legacy:
                            self.n_legacy_ignored += 1
                            continue
                        if cur is not None and cur != sig:
                            self.n_other_ignored += 1
                            continue
                    M, tt, r, nd = int(t[0]), int(t[2]), t[3], int(t[4])
                    core = tuple(sorted((int(t[i]), int(t[i + 1])) for i in range(6, len(t), 2)))
                    if r == 'FAIL':
                        self.fails[M][tt].add(core)
                        self.n += 1
                    elif r == 'CAP':
                        qk = (core, tt)
                        self.capped[M][qk] = max(self.capped[M].get(qk, 0), nd - 1)
                        self.n += 1


class Win(g.Win):
    """g7f_lcm.Win with a selectable stage-2 binary (g7f_window or the equivalent g7f_window2).
    check() waits for the answer only until the --hard limit STOP_AT; then the decider process is
    killed and Deadline is raised (nothing is recorded for that query)."""
    def __init__(self, T, cap=None, binary='g7f_window', extra=()):
        import subprocess
        args = [os.path.join(f2.HERE, binary), str(T)] + (['--cap', str(cap)] if cap else []) + list(extra)
        self.p = subprocess.Popen(args, stdin=subprocess.PIPE, stdout=subprocess.PIPE,
                                  stderr=subprocess.DEVNULL, text=True, bufsize=1)

    def check(self, M, primes, v):
        import select
        line = 'D %d %s\n' % (M, ' '.join('%d %d' % (p, e) for p, e in zip(primes, v) if e))
        self.p.stdin.write(line)
        self.p.stdin.flush()
        while True:
            wait = STOP_AT[0] - time.time()
            if wait <= 0:
                self.p.kill()
                self.p.wait()
                raise Deadline()
            r, _, _ = select.select([self.p.stdout], [], [], min(wait, 3600.0))
            if r:
                break
        raw = self.p.stdout.readline()
        out = raw.split()
        return parse_answer(line, raw, out)


class EchoMismatch(RuntimeError):
    """the decider's answer does not echo the query (or the decider closed its output)"""


def parse_answer(query, raw, out):
    """Check the echo "D M p e ... RES nodes ..." of g7f_window/g7f_window2 against the query line
    "D M p e ..." and return (RES, nodes, out); raise EchoMismatch otherwise."""
    q = query.split()
    if not raw.endswith('\n') or not out:
        raise EchoMismatch('decider gave no complete answer to %r (got %r)' % (query.strip(), raw))
    ri = next((i for i, x in enumerate(out) if x in ('OK', 'CAP', 'FAIL')), None)
    if ri is None or out[:ri] != q or ri + 1 >= len(out) or not out[ri + 1].isdigit():
        raise EchoMismatch('decider answer %r does not echo the query %r' % (raw.strip(), query.strip()))
    return out[ri], int(out[ri + 1]), out


class Dec(s2.Decider):
    def __init__(self, binary='g7f_window', extra=()):
        s2.Decider.__init__(self)
        self.binary = binary
        self.extra = tuple(extra)

    def ok(self, M, d, t, cap=None):
        key = (t, cap)
        if key not in self.w:
            self.w[key] = Win(t, cap, self.binary, self.extra)
        ps = sorted(d)
        try:
            st, nd, out = self.w[key].check(M, ps, tuple(d[p] for p in ps))
        except Deadline:
            del self.w[key]           # killed in flight
            raise
        except EchoMismatch:
            w = self.w.pop(key)
            w.p.kill()
            w.p.wait()
            raise
        return st, nd


def opts(a, name):
    return [a[i + 1] for i in range(len(a)) if a[i] == name]


if __name__ == '__main__':
    a = sys.argv[1:]
    opt = f2.opt
    if a[0] == '--check':
        sys.exit(0 if check(a[1], int(a[2]), int(a[3]), opt(a, '--PF', 23, int), opt(a, '--T', 9, int),
                            seeds=opts(a, '--seed-cert')) else 1)
    assert a[0] == 'run'
    Mlo, Mhi, prefix = int(a[1]), int(a[2]), a[3]
    PF = opt(a, '--PF', 23, int)
    T = opt(a, '--T', 9, int)
    deadline = opt(a, '--deadline', 1e18, float)
    sched = parse_sched(opt(a, '--sched', '11c,17c,23c,11,17,23', str), opt(a, '--cap', 300000, int))
    assert all(P0 <= PF and g7f_core.isprime(P0) for P0, _, _ in sched)
    win_bin, win_extra = opt(a, '--win', 'g7f_window', str), ['--refl'] if '--refl' in a else []
    sig = decider_sig(win_bin, win_extra)
    memo = QMemo(opts(a, '--qmemo') + ([opt(a, '--qlog', None, str)] if '--qlog' in a else []),
                 sig=sig, legacy='--qmemo-legacy' in a)
    qlog = open(opt(a, '--qlog', None, str), 'a') if '--qlog' in a else None
    if qlog:
        qlog.write(DEC_TAG + sig + '\n')
        qlog.flush()
    cache = s2.Cache()
    K, _ = load(prefix)
    for sd in opts(a, '--seed-cert'):
        Ks, _ = load(sd)
        for cid, v in Ks.items():
            if cid in K and K[cid] != v:
                raise ValueError('conflicting duplicate K id %d between %s and %s' % (cid, prefix, sd))
        K.update(Ks)
    for cid, (M0, t, core) in sorted(K.items()):
        if t <= T:
            cache.add(cid, M0, t, core)
    cache.n = max(cache.n, max(K) + 1 if K else 0)
    cache_ids.update(K)
    if '--id-base' in a:
        base = opt(a, '--id-base', 0, int)
        # window of width IDW (fixed 2026-11-27: a width of 10^7 made part 0 (base 10^6) continue after
        # part 1's ids (base 2*10^6) once it had seeded part 1's file, and both allocated the same ids)
        own = [cid for cid in K if base <= cid < base + IDW]
        ID[0] = max(own) + 1 if own else base
        ID[1] = base + IDW
        assert not any(ID[0] <= cid < ID[1] for cid in K)
    dec = Dec(win_bin, win_extra)
    part = [int(x) for x in opts(a, '--part')[0].split('/')] if '--part' in a else [0, 1]
    done = set()
    if os.path.exists(prefix + '.log.txt'):
        for L in open(prefix + '.log.txt'):
            t = L.split()
            if len(t) > 9 and t[0] == 'M' and t[t.index('bad') + 1] == '0':
                done.add(int(t[1]))
    Ms = [M for M in range(Mlo, Mhi + 1) if f2.is_composite(M)]
    Ms = [M for i, M in enumerate(Ms) if i % part[1] == part[0] and M not in done]
    if '--only' in a:
        Ms = [int(x) for x in opts(a, '--only')[0].split(',') if f2.is_composite(int(x)) and int(x) not in done]
    start = time.time()
    STOP_AT[0] = start + opt(a, '--hard', 2700, float)
    allok, Mdone, aborted = True, Mlo - 1, False
    with open(prefix + '.cert.txt', 'a') as fc, open(prefix + '.log.txt', 'a') as fl:
        fl.write('# g7f_front3 MLO=%d MHI=%d part=%d/%d Ms=%s win=%s PF=%d T=%d sched=%s cached_cores=%d memo_lines=%d memo_ignored_legacy=%d memo_ignored_other=%d decider=[%s] seeds=%s start %s\n' % (
            Mlo, Mhi, part[0], part[1], ','.join(map(str, Ms)), dec.binary + ''.join(' ' + x for x in dec.extra), PF, T, ','.join(tok_name(*x) + cap_str(x[2]) for x in sched), len(K),
            memo.n, memo.n_legacy_ignored, memo.n_other_ignored, sig, opts(a, '--seed-cert'), time.strftime('%Y-%m-%d %H:%M:%S UTC', time.gmtime())))
        fl.flush()
        finished = []
        for M in Ms:
            if time.time() - start > deadline:
                break
            try:
                ok = certify_M(M, PF, sched, T, dec, cache, fc, fl, qlog=qlog, memo=memo)
                allok &= ok
                if ok:
                    finished.append(M)
            except Deadline:
                fl.write('# ABORTED M %d at the wall-clock limit (its K lines are valid; M not done)\n' % M)
                aborted = True
                break
        fl.write('# CLOSED in this invocation: %s; still to do in this part: %s\n' % (
            ' '.join(map(str, finished)) or '-', ' '.join(str(M) for M in Ms if M not in finished) or '-'))
    dec.close()
    sys.exit(3 if aborted else 0 if allok else 1)
