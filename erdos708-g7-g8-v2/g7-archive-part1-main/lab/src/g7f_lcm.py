"""Stage 2 by lcm groups (notes/g7-range440-2026-11-claude.md, Lemma LCM).

  python3 src/g7f_lcm.py M OUTPREFIX [--T 9] [--gcap NODES] [--enum-flags ...]
  python3 src/g7f_lcm.py --check OUTPREFIX         (re-verify a finished certificate, no window code)

Lemma LCM [proved, trivial]: h(A, I) depends on A only through P = prod A (Entry 0 §1(d)) and is
monotone under divisibility: if P | L and some B in I has L | prod B, then P | prod B.  So if the
window stage certifies max_I h(L, I) <= T for a demand L (a lcm of products of residue sets, which
satisfies inequality (K) prime by prime because each factor does), every residue set whose product
divides L has h <= T on every window.

Procedure for one M:
  1. run `g7f_enum M M --keepS` (stage 1, unchanged), collect the residue R(M) and the distinct
     exponent vectors of the products (identical products are one check);
  2. keep only the divisibility-maximal vectors (a vector dividing another one is implied by it);
  3. group the maximal vectors by their large-prime part (primes >= LP, default 11) and certify
     the group lcm with `g7f_window T` (node cap --gcap); on FAIL or CAP split the group in two
     along the coordinate with the largest exponent spread and recurse; singletons run with no cap.
Outputs:
  OUTPREFIX.cert.txt  one line "C M p e p e ..." per certified demand (all certified OK);
  OUTPREFIX.log.txt   census, counts, timings, and any singleton that is not OK (a FAIL there is a
                      residue set with h_cap >= T+1 on some window: re-check with exact h).
The --check mode re-reads the stage-1 residue (recomputed by g7f_enum) and verifies that every
residue product divides some certified demand (pure integer arithmetic), and prints the verdict.
"""
import sys, os, subprocess, time, collections

HERE = os.path.dirname(os.path.abspath(__file__))


def factor(n):
    f = {}
    d = 2
    while d * d <= n:
        while n % d == 0:
            f[d] = f.get(d, 0) + 1
            n //= d
        d += 1
    if n > 1:
        f[n] = f.get(n, 0) + 1
    return f


def residue(M, eflags):
    p = subprocess.run([os.path.join(HERE, 'g7f_enum'), str(M), str(M)] + eflags,
                       stdout=subprocess.PIPE, text=True, check=True)
    sets, census = [], None
    for line in p.stdout.splitlines():
        if line.startswith('R '):
            t = line.split()
            sets.append(tuple(int(x) for x in t[2:9]))
        elif line.startswith('M '):
            census = line.strip()
    return sets, census


def vec_of(A, primes):
    f = collections.Counter()
    for a in A:
        for p, e in factor(a).items():
            f[p] += e
    return tuple(f.get(p, 0) for p in primes)


def maximal(vecs):
    """divisibility-maximal elements of a set of exponent vectors (exact)."""
    import numpy as np
    vs = sorted(set(vecs), key=lambda v: (-sum(v), v))
    if not vs:
        return []
    arr = np.array(vs, dtype=np.int16)
    keep = np.zeros((len(vs), arr.shape[1]), dtype=np.int16)
    nk = 0
    out = []
    for i, v in enumerate(vs):
        # a vector can only be dominated by one with a larger or equal coordinate sum (earlier)
        if nk and np.any(np.all(keep[:nk] >= arr[i], axis=1)):
            continue
        keep[nk] = arr[i]
        nk += 1
        out.append(v)
    return out


class Win:
    def __init__(self, T, cap=None):
        args = [os.path.join(HERE, 'g7f_window'), str(T)]
        if cap:
            args += ['--cap', str(cap)]
        self.p = subprocess.Popen(args, stdin=subprocess.PIPE, stdout=subprocess.PIPE,
                                  stderr=subprocess.DEVNULL, text=True, bufsize=1)

    def check(self, M, primes, v):
        line = 'D %d %s\n' % (M, ' '.join('%d %d' % (p, e) for p, e in zip(primes, v) if e))
        self.p.stdin.write(line)
        self.p.stdin.flush()
        out = self.p.stdout.readline().split()
        if 'OK' in out:
            return 'OK', int(out[out.index('OK') + 1]), out
        if 'CAP' in out:
            return 'CAP', int(out[out.index('CAP') + 1]), out
        return 'FAIL', int(out[out.index('FAIL') + 1]), out

    def close(self):
        self.p.stdin.close()
        self.p.wait()


def lcmv(vs):
    return tuple(max(c) for c in zip(*vs))


def run(M, prefix, T=9, gcap=200000, LP=11, eflags=('--keepS',)):
    t0 = time.time()
    sets, census = residue(M, list(eflags))
    t1 = time.time()
    primes = sorted({p for A in sets for a in A for p in factor(a)})
    vecs = [vec_of(A, primes) for A in sets]
    distinct = set(vecs)
    mx = maximal(distinct)
    t2 = time.time()
    groups = collections.defaultdict(list)
    for v in mx:
        key = v if LP <= 0 else tuple(e for p, e in zip(primes, v) if p >= LP)
        groups[key].append(v)
    wg, ws = Win(T, gcap), Win(T)
    certs, bad = [], []
    stats = collections.Counter()

    def solve(G):
        L = lcmv(G)
        if len(G) == 1:
            st, nd, out = ws.check(M, primes, L)
            stats['single_' + st] += 1
            stats['nodes'] += nd
            if st == 'OK':
                certs.append(L)
            else:
                bad.append((L, ' '.join(out)))
            return
        st, nd, out = wg.check(M, primes, L)
        stats['group_' + st] += 1
        stats['nodes'] += nd
        if st == 'OK':
            certs.append(L)
            return
        # split along the coordinate with the largest spread (ties: smaller prime first)
        best, bi = -1, 0
        for i in range(len(primes)):
            col = [v[i] for v in G]
            s = max(col) - min(col)
            if s > best:
                best, bi = s, i
        col = sorted(v[bi] for v in G)
        thr = col[len(col) // 2]
        lo = [v for v in G if v[bi] < thr]
        hi = [v for v in G if v[bi] >= thr]
        if not lo or not hi:
            lo, hi = G[:len(G) // 2], G[len(G) // 2:]
        solve(lo)
        solve(hi)

    for key in sorted(groups):
        solve(groups[key])
    wg.close()
    ws.close()
    t3 = time.time()
    # self-check: every residue vector divides a certificate
    cs = certs
    uncovered = 0
    for v in distinct:
        if not any(all(a <= b for a, b in zip(v, c)) for c in cs):
            uncovered += 1
    with open(prefix + '.cert.txt', 'a') as f:
        for c in certs:
            f.write('C %d %s\n' % (M, ' '.join('%d %d' % (p, e) for p, e in zip(primes, c) if e)))
    with open(prefix + '.log.txt', 'a') as f:
        f.write('%s\n' % census)
        f.write('M %d residue %d distinctP %d maximalP %d groups %d certs %d %s bad %d uncovered %d '
                'stage1 %.1f prep %.1f stage2 %.1f wall %.1f\n' % (
                    M, len(sets), len(distinct), len(mx), len(groups), len(certs),
                    ' '.join('%s %d' % kv for kv in sorted(stats.items())), len(bad), uncovered,
                    t1 - t0, t2 - t1, t3 - t2, t3 - t0))
        for L, o in bad:
            f.write('BAD %s\n' % o)
    return len(bad) == 0 and uncovered == 0


def check(prefix, eflags=('--keepS',)):
    certs = collections.defaultdict(list)
    for line in open(prefix + '.cert.txt'):
        t = line.split()
        if t[0] != 'C':
            continue
        M = int(t[1])
        d = {int(t[i]): int(t[i + 1]) for i in range(2, len(t), 2)}
        certs[M].append(d)
    allok = True
    for M in sorted(certs):
        sets, census = residue(M, list(eflags))
        bad = 0
        for A in sets:
            f = collections.Counter()
            for a in A:
                for p, e in factor(a).items():
                    f[p] += e
            if not any(all(c.get(p, 0) >= e for p, e in f.items()) for c in certs[M]):
                bad += 1
        print('M %d residue %d certs %d uncovered %d' % (M, len(sets), len(certs[M]), bad))
        allok &= bad == 0
    print('verdict', 'ALL COVERED' if allok else 'NOT COVERED')
    return allok


if __name__ == '__main__':
    a = sys.argv[1:]
    if a and a[0] == '--check':
        sys.exit(0 if check(a[1]) else 1)
    M, prefix = int(a[0]), a[1]
    T, gcap, LP = 9, 200000, 11
    if '--T' in a:
        T = int(a[a.index('--T') + 1])
    if '--gcap' in a:
        gcap = int(a[a.index('--gcap') + 1])
    if '--LP' in a:
        LP = int(a[a.index('--LP') + 1])
    ok = run(M, prefix, T, gcap, LP)
    sys.exit(0 if ok else 1)
