"""refg7m_f3cover_m2_claude.py -- referee R35 (Entry 169, Theorem F3), machine 2. Own code.

Independent per-M coverage check of Theorem F3 for the claimed M of Entry 169, in two parts:

 (A) hint-free [main verdict]: the stage-1 enumeration of R29 (refg7m_pool_m2_claude.py + refg7m_enum_m2_claude.c,
     refereed in Entry 166: every 6-subset of the pool of A(M) with <= 1 element in (M/9, M/7], plus M; distinct fine
     vectors at P_F = 23), then refg7m_f3cover_m2_claude.c: own exact Pareto maxima and, for every maximum, an own
     search for a Theorem F3 certificate (plain, or with pieces) from the K lines alone (M0 <= M), without reading
     any F/G line.  The K lines are taken as true (their truth is checked by the separate re-decide).
 (B) line audit: every F/G line of the authors at M is checked against the condition of Theorem F3 with my own
     Python code (not g7f_front3.valid_line): f in my maxima; K id resolved over the five files (ids unique);
     M0 <= M; pieces p_j prime in [P0, 23), used <= f_p times; m_j >= 1 a product of primes < P0; sum of the m_j's
     exponent vectors <= c_P0(f); gamma = c_P0(f) - sum <= K-core (id -1: gamma = 1, t = 0); (t + j) p_j m_j <= M
     in the listed order; t + kappa_P0(f) <= 9.  Also: the line vectors equal my maxima as a set.

K sources (as in results/g7f/cheap/check_99_124.txt): cheap/{prod0,prod1,cmpB}.cert.txt.gz, strip/main.cert.txt.gz,
front2/prod.cert.txt.gz; R35b (2026-11-27) adds close119/{parta,partb,partc}.cert.txt.gz (Entry 172) and the options
--files, --drop FILE:M0, --dropid IDS, --ref LIST, --bin NAME, --reuse, --noaudit (controls), plus (file, M0) census of the covering K lines.

usage (from src/): python3 refg7m_f3cover_m2_claude.py [OPTIONS] WORKDIR M [M ...]  > out.txt
  (needs ./refg7m_enum_m2_claude and ./refg7m_f3cover_m2_claude built with gcc -O2 in WORKDIR)
"""
import sys, os, gzip, subprocess, time, collections

RES = os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'results', 'g7f')
FILES = ['cheap/prod0', 'cheap/prod1', 'cheap/cmpB', 'strip/main', 'front2/prod',
         'close119/parta', 'close119/partb', 'close119/partc']   # R35b: the three close119 files (Entry 172) added
OPT = {'files': None, 'drop': [], 'dropid': set(), 'ref': None, 'reuse': False, 'noaudit': False,
       'bin': 'refg7m_f3cover_m2_claude'}
SMALL = [2, 3, 5, 7, 11, 13, 17, 19]
T = 9


def factor(n):
    f = collections.Counter()
    d = 2
    while d * d <= n:
        while n % d == 0:
            f[d] += 1
            n //= d
        d += 1
    if n > 1:
        f[n] += 1
    return f


def isprime(n):
    return n > 1 and factor(n) == {n: 1}


def load():
    use_files = OPT['files'] if OPT['files'] is not None else list(range(len(FILES)))
    K = {}            # id -> (src, M0, t, core tuple over SMALL)
    lines = collections.defaultdict(list)   # M -> [(kind, src, id, P0, f, pieces)]
    for si, name in enumerate(FILES):
        if si not in use_files:
            continue
        with gzip.open(os.path.join(RES, name + '.cert.txt.gz'), 'rt') as fh:
            for ln in fh:
                if ln.startswith('K '):
                    w = ln.split()
                    kid, M0, t = int(w[1]), int(w[2]), int(w[3])
                    d = {}
                    for i in range(4, len(w), 2):
                        p, e = int(w[i]), int(w[i + 1])
                        if p not in SMALL or p in d or e < 1:
                            raise SystemExit('bad K line ' + ln)
                        d[p] = e
                    if kid in K:
                        raise SystemExit('duplicate K id %d' % kid)
                    K[kid] = (si, M0, t, tuple(d.get(p, 0) for p in SMALL))
                elif ln.startswith('F ') or ln.startswith('G '):
                    head, _, tail = ln.partition('|')
                    w = head.split()
                    M, kid, P0 = int(w[1]), int(w[2]), int(w[3])
                    f = tuple(int(x) for x in w[4:])
                    if len(f) != 9:
                        raise SystemExit('bad F/G line ' + ln)
                    pw = [int(x) for x in tail.split()]
                    if len(pw) % 2:
                        raise SystemExit('bad pieces ' + ln)
                    pieces = [(pw[i], pw[i + 1]) for i in range(0, len(pw), 2)]
                    if w[0] == 'F' and pieces:
                        raise SystemExit('F line with pieces ' + ln)
                    lines[M].append((w[0], si, kid, P0, f, pieces))
    return K, lines


def line_ok(M, K, kid, P0, f, pieces):
    """Theorem F3 condition for one line; returns None if valid, else the reason."""
    if not isprime(P0) or P0 > 23:
        return 'P0'
    nc = sum(1 for p in SMALL if p < P0)
    c = list(f[:nc])
    kap = f[8] + sum(f[i] for i in range(nc, 8))
    if kid == -1:
        t, core = 0, (0,) * 8
    else:
        if kid not in K:
            return 'unknown id'
        _, M0, t, core = K[kid]
        if M0 > M:
            return 'M0 > M'
        if t < 1:
            return 't < 1'
    used = collections.Counter()
    S = [0] * nc
    for j, (p, m) in enumerate(pieces, 1):
        if not isprime(p) or not (P0 <= p < 23):
            return 'piece prime'
        used[p] += 1
        if used[p] > f[SMALL.index(p)]:
            return 'piece prime used > f_p'
        if m < 1:
            return 'm < 1'
        for q, e in factor(m).items():
            if q >= P0:
                return 'm has prime >= P0'
            S[SMALL.index(q)] += e
        if (t + j) * p * m > M:
            return 'room (t+j)pm > M'
    if any(S[i] > c[i] for i in range(nc)):
        return 'sum m > c'
    gam = [c[i] - S[i] for i in range(nc)]
    if any(gam[i] > core[i] for i in range(nc)):
        return 'gamma not <= K core'
    if t + kap > T:
        return 't + kappa > 9'
    return None


def dropped(si, M0):
    for spec in OPT['drop']:
        f, _, m = spec.partition(':')
        if (f == '*' or FILES.index(f) == si) and (m == '*' or int(m) == M0):
            return True
    return False


def load_ref(path):
    """K lines of a ref list ("M0 t p e p e ...") as a set of (M0, t, core tuple)."""
    R = set()
    with gzip.open(path, 'rt') as fh:
        for ln in fh:
            if ln.startswith('#') or not ln.strip():
                continue
            w = [int(x) for x in ln.split()]
            d = dict(zip(w[2::2], w[3::2]))
            R.add((w[0], w[1], tuple(d.get(p, 0) for p in SMALL)))
    return R


def main():
    args = sys.argv[1:]
    while args and args[0].startswith('--'):
        a = args.pop(0)
        if a == '--files':          # comma list of indices into FILES or names
            OPT['files'] = [int(x) if x.isdigit() else FILES.index(x) for x in args.pop(0).split(',')]
        elif a == '--drop':         # FILE:M0, *:M0 or FILE:* -- K lines excluded from Method A
            OPT['drop'].append(args.pop(0))
        elif a == '--dropid':       # comma list of K ids excluded from Method A
            OPT['dropid'] |= {int(x) for x in args.pop(0).split(',')}
        elif a == '--bin':          # checker binary name in WORK (e.g. a -DNOPIECES build)
            OPT['bin'] = args.pop(0)
        elif a == '--ref':          # keep only K lines whose (M0, t, core) is in this ref list (Method A)
            OPT['ref'] = args.pop(0)
        elif a == '--reuse':        # reuse WORK/v<M>.bin and WORK/n<M>.txt from an earlier run (same stage 1)
            OPT['reuse'] = True
        elif a == '--noaudit':
            OPT['noaudit'] = True
        else:
            raise SystemExit('unknown option ' + a)
    work = args[0]
    Ms = [int(x) for x in args[1:]]
    t0 = time.time()
    K, lines = load()
    ref = load_ref(OPT['ref']) if OPT['ref'] else None
    kfile = os.path.join(work, 'klines.txt')
    nkept = 0
    with open(kfile, 'w') as fh:
        for kid, (si, M0, t, core) in K.items():
            if kid in OPT['dropid'] or dropped(si, M0) or (ref is not None and (M0, t, core) not in ref):
                continue
            nkept += 1
            fh.write('%d %d %d %s\n' % (si, M0, t, ' '.join(map(str, core))))
    for kid in sorted(OPT['dropid']):
        if kid in K:
            si, M0, t, core = K[kid]
            same = [k2 for k2, v in K.items() if k2 != kid and v[1:] == (M0, t, core)]
            print('# dropid %d: %s M0 %d t %d core %s; other ids with the same (M0, t, core): %s' % (
                kid, FILES[si], M0, t, core, same))
        else:
            print('# dropid %d: not among the loaded K lines' % kid)
    print('# options: %s; K lines given to Method A: %d' % (
        {k: v for k, v in OPT.items() if v}, nkept))
    nM0 = collections.Counter(v[1] for v in K.values())
    print('# K lines loaded: %d (ids unique over the loaded files); by source %s' % (
        len(K), dict(collections.Counter(FILES[v[0]] for v in K.values()))))
    print('# K lines with M0 in {119, 121, 123}: %s' % {m: nM0[m] for m in (119, 121, 123)})
    print('# load %.1f s' % (time.time() - t0))
    here = os.path.dirname(os.path.abspath(__file__))
    for M in Ms:
        ts = time.time()
        if isprime(M):
            print('M %d prime: not checked (Lemma A / Lemma PM)' % M)
            continue
        pin = os.path.join(work, 'pool%d.in' % M)
        with open(pin, 'w') as fh:
            r = subprocess.run([sys.executable, os.path.join(here, 'refg7m_pool_m2_claude.py'), str(M)],
                               stdout=fh, stderr=subprocess.PIPE, text=True, check=True)
        poolsz = int(r.stderr.split()[3])
        vb = os.path.join(work, 'v%d.bin' % M)
        nf = os.path.join(work, 'n%d.txt' % M)
        if OPT['reuse'] and os.path.exists(vb) and os.path.exists(nf):
            nsets = int(open(nf).read())
        else:
            with open(pin) as fh:
                r = subprocess.run([os.path.join(work, 'refg7m_enum_m2_claude'), vb], stdin=fh,
                                   stdout=subprocess.PIPE, text=True, check=True)
            nsets = int(r.stdout.split()[1])
            with open(nf, 'w') as fh:
                fh.write(str(nsets))
        mx = os.path.join(work, 'max%d.txt' % M)
        r = subprocess.run([os.path.join(work, OPT['bin']), vb, kfile, str(M), mx],
                           stdout=subprocess.PIPE, text=True, check=True)
        out = r.stdout.strip().split('\n')
        summ = [l for l in out if l.startswith('M ')][0]
        src = [l for l in out if l.startswith('SRC')][0]
        use = [l for l in out if l.startswith('USE')][0]
        uncov = [l for l in out if l.startswith('UNCOVERED')]
        w = summ.split()
        nmax, unc = int(w[5]), int(w[-1])
        plain = list(map(int, w[9:14]))
        piec = list(map(int, w[17:22]))
        te = time.time() - ts
        # (B) line audit
        mymax = set()
        with open(mx) as fh:
            for l in fh:
                mymax.add(tuple(int(x) for x in l.split()))
        L = [] if OPT['noaudit'] else lines.get(M, [])
        lv = collections.Counter(x[4] for x in L)
        bad = collections.Counter()
        npieces = 0
        notmax = 0
        for kind, si, kid, P0, f, pieces in L:
            if pieces:
                npieces += 1
            if f not in mymax:
                notmax += 1
            why = line_ok(M, K, kid, P0, f, pieces)
            if why:
                bad[why] += 1
        same = set(lv) == mymax
        dup = sum(1 for v in lv.values() if v > 1)
        missing = len(mymax - set(lv))
        print('M %d pool %d sets %d maxima %d | A: covered %d (plain %d: %s; pieces %d: %s) uncovered %d | '
              'B: lines %d (with pieces %d) frontier %s missing %d notmax %d dupvec %d invalid %d %s | %.1f s' % (
                  M, poolsz, nsets, nmax, nmax - unc, sum(plain), '/'.join(map(str, plain)), sum(piec),
                  '/'.join(map(str, piec)), unc, len(L), npieces, 'SAME' if same else 'DIFF', missing, notmax, dup,
                  sum(bad.values()), dict(bad) if bad else '', te + (time.time() - ts - te)))
        print('  ' + summ)
        print('  ' + src)
        # (source file, M0) of the representative K line of my certificates
        uh = collections.Counter()
        for tok in use.split()[1:]:
            a, b, c = tok.split(':')
            uh[(FILES[int(a)], int(b))] += int(c)
        byM0 = collections.Counter()
        for (fn, m0), c in uh.items():
            byM0[m0] += c
        print('  USE by file: %s' % dict(sorted(collections.Counter(
            {fn: sum(c for (f2, _), c in uh.items() if f2 == fn) for fn, _ in uh}).items())))
        print('  USE M0>=110 by (file, M0): %s' % {'%s:%d' % k: c for k, c in sorted(uh.items()) if k[1] >= 110})
        if L:
            # authors' lines: (file, M0) of the K line their id names; ref-list membership
            ah = collections.Counter()
            for kind, si, kid, P0, f, pieces in L:
                if kid == -1:
                    ah[('empty', -1)] += 1
                else:
                    ah[(FILES[K[kid][0]], K[kid][1])] += 1
            print('  AUTHORS by file: %s' % dict(sorted(collections.Counter(
                {fn: sum(c for (f2, _), c in ah.items() if f2 == fn) for fn, _ in ah}).items())))
            print('  AUTHORS M0>=110 by (file, M0): %s' % {'%s:%d' % k: c for k, c in sorted(ah.items())
                                                            if k[1] >= 110})
        for u in uncov[:50]:
            print('  ' + u)
        sys.stdout.flush()
    print('# total %.1f s' % (time.time() - t0))


if __name__ == '__main__':
    main()
