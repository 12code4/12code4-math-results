"""refg7m_sample_m2_claude.py -- end-to-end sampled check of "h <= 9" for 7-sets with max M,
independent of the authors' K/V certificates (referee of Entry 150, machine 2).

mode 'gen': python3 refg7m_sample_m2_claude.py gen M N SEED RESIDUEFILE OUTPREFIX
  draws N random 7-sets A with max A = M from each of two families:
    'res'  : uniformly from the stage-1 residue R(M) (lines "R M a1..a7" in RESIDUEFILE);
    'out'  : uniformly from the sets satisfying Lemma A (a), (b), (e) only (non-max elements
             composite in (M/9, M), at most one in (M/9, M/7]) that are NOT in R(M), i.e. sets
             that stage 1's peel/need filters (L3, L4) removed;
  and writes OUTPREFIX.sets (tag, A) and OUTPREFIX.P11.in: one checker line per distinct
  (core_11(prod A), 9 - k_11(prod A)), i.e. "M t p e ...", the Lemma PD + LCM sufficient
  condition at P0 = 11.
mode 'next': python3 refg7m_sample_m2_claude.py next OUTPREFIX P0a,P0b,... P0  -- for sets
  whose lines at every earlier level P0a, P0b, ... were not OK (from OUTPREFIX.P<P0prev>.out), writes OUTPREFIX.P<P0>.in
  (P0 = 0 means the full product, t = 9).
mode 'sum': python3 refg7m_sample_m2_claude.py sum OUTPREFIX P0list -- per-set verdict.
"""
import sys, random, collections


def factor(n):
    f = collections.Counter()
    d = 2
    while d * d <= n:
        while n % d == 0:
            f[d] += 1; n //= d
        d += 1
    if n > 1:
        f[n] += 1
    return f


def isprime(n):
    return n > 1 and all(n % q for q in range(2, int(n ** 0.5) + 1))


def line_for(M, A, P0):
    f = collections.Counter()
    for a in A:
        f.update(factor(a))
    if P0 == 0:
        core, k = dict(f), 0
    else:
        core = {p: e for p, e in f.items() if p < P0}
        k = sum(e for p, e in f.items() if p >= P0)
    return '%d %d %s' % (M, 9 - k, ' '.join('%d %d' % (p, core[p]) for p in sorted(core)))


def main():
    a = sys.argv[1:]
    if a[0] == 'gen':
        M, N, seed, resf, out = int(a[1]), int(a[2]), int(a[3]), a[4], a[5]
        rnd = random.Random(seed)
        R = []
        for ln in open(resf):
            if ln.startswith('R '):
                R.append(tuple(int(x) for x in ln.split()[2:9]))
        Rs = set(R)
        pool = [d for d in range(2, M) if 9 * d > M and not isprime(d)]
        low = [d for d in pool if 7 * d <= M]
        high = [d for d in pool if 7 * d > M]
        sets = [('res', A) for A in rnd.sample(R, min(N, len(R)))]
        got, tries = 0, 0
        while got < N and tries < 10 ** 6:
            tries += 1
            nl = rnd.choice([0, 1]) if low else 0
            if len(high) < 6 - nl:
                break
            S = tuple(sorted(rnd.sample(low, nl) + rnd.sample(high, 6 - nl) + [M]))
            if S in Rs:
                continue
            sets.append(('out', S)); got += 1
        with open(out + '.sets', 'w') as f:
            for tag, A in sets:
                f.write('%s %s\n' % (tag, ' '.join(map(str, A))))
        lines = sorted({line_for(M, A, 11) for _, A in sets})
        open(out + '.P11.in', 'w').write('\n'.join(lines) + '\n')
        print('M', M, 'res', sum(t == 'res' for t, _ in sets), 'out', got, 'P11 lines', len(lines))
    elif a[0] == 'next':
        out, prev, p0 = a[1], [int(x) for x in a[2].split(',')], int(a[3])
        need = set()
        for ln in open(out + '.sets'):
            t = ln.split(); A = tuple(map(int, t[1:])); M = max(A)
            if not any(line_for(M, A, q) in ok_lines(out, q) for q in prev):
                need.add(line_for(M, A, p0))
        open('%s.P%d.in' % (out, p0), 'w').write(''.join(x + '\n' for x in sorted(need)))
        print('next', p0, len(need))
    elif a[0] == 'sum':
        out, plist = a[1], [int(x) for x in a[2].split(',')]
        cnt = collections.Counter()
        for ln in open(out + '.sets'):
            t = ln.split(); A = tuple(map(int, t[1:])); M = max(A)
            v = 'UNRESOLVED'
            for p0 in plist:
                if line_for(M, A, p0) in ok_lines(out, p0):
                    v = 'OK@%d' % p0; break
            cnt[(t[0], v)] += 1
        print(out, dict(sorted(cnt.items())))


_okc = {}


def ok_lines(out, p0):
    """checker output lines 'OK M m T t p^e ...' -> set of input lines 'm t p e ...'."""
    if (out, p0) in _okc:
        return _okc[(out, p0)]
    s = set()
    try:
        for ln in open('%s.P%d.out' % (out, p0)):
            t = ln.split()
            if t[0] != 'OK':
                continue
            M, T = t[2], t[4]
            dem = []
            for x in t[5:]:
                if '^' not in x:
                    break
                p, e = x.split('^'); dem.append('%s %s' % (p, e))
            s.add('%s %s %s' % (M, T, ' '.join(dem)))
    except FileNotFoundError:
        pass
    _okc[(out, p0)] = s
    return s


if __name__ == '__main__':
    main()
