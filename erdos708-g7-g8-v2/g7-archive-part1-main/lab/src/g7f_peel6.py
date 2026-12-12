"""Exact-peel certification of a stage-1 residue (notes/g7-range440-2026-11-claude.md, Lemma EP).

  python3 src/g7f_peel6.py M OUTPREFIX [--T6 7] [--limit N] [--seed S]

Lemma EP [proved, from the Peeling Lemma and monotonicity of W'-packability in u]: for a 7-set A with
max M and x in A \\ {M}, if x is W'-packable at (t, 2) relative to M and h(A \\ {x}, I) <= t for every
window I of length M, then h(A, I) <= t + 2 on every window.  With t = 7 this certifies h(A) <= 9.

Procedure: for each A in R(M) (from `g7f_enum M M --keepS`), try the 6-subsets X = A \\ {x} with x
packable at (7, 2), most-shared first; each distinct X is decided once ("max_I h(X, I) <= 7?") by
`g7f_window 7` (exact B&B, Lemma BB); A is certified by the first X that is OK.  Sets with no OK X
are written to OUTPREFIX.rest.txt (R-lines) for the direct stage 2 (`g7f_window 9`).
Outputs: OUTPREFIX.p6.txt (one line per decided 6-set: "X a1..a6 OK|FAIL|CAP nodes t"),
OUTPREFIX.rest.txt, OUTPREFIX.log.txt (counts, timings).
"""
import sys, os, subprocess, time, collections, random

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import g7f_core  # packable (Lemma K), validated against g7_lower_opus.packable


def factor_list(n):
    out, d = [], 2
    while d * d <= n:
        while n % d == 0:
            out.append(d)
            n //= d
        d += 1
    if n > 1:
        out.append(n)
    return sorted(out, reverse=True)


def residue(M, eflags=('--keepS',)):
    p = subprocess.run([os.path.join(HERE, 'g7f_enum'), str(M), str(M)] + list(eflags),
                       stdout=subprocess.PIPE, text=True, check=True)
    sets, census = [], None
    for line in p.stdout.splitlines():
        if line.startswith('R '):
            sets.append(tuple(int(x) for x in line.split()[2:9]))
        elif line.startswith('M '):
            census = line.strip()
    return sets, census


class Win:
    def __init__(self, T, cap=None):
        args = [os.path.join(HERE, 'g7f_window'), str(T)]
        if cap:
            args += ['--cap', str(cap)]
        self.p = subprocess.Popen(args, stdin=subprocess.PIPE, stdout=subprocess.PIPE,
                                  stderr=subprocess.DEVNULL, text=True, bufsize=1)

    def check(self, X):
        self.p.stdin.write('S %s\n' % ' '.join(map(str, X)))
        self.p.stdin.flush()
        out = self.p.stdout.readline().split()
        for st in ('OK', 'FAIL', 'CAP'):
            if st in out:
                return st, int(out[out.index(st) + 1]), float(out[-1][2:])
        raise RuntimeError(out)

    def close(self):
        self.p.stdin.close()
        self.p.wait()


def run(M, prefix, T6=7, limit=None, seed=None, cap=None):
    t0 = time.time()
    sets, census = residue(M)
    if limit is not None and limit < len(sets):
        rng = random.Random(seed)
        sets = rng.sample(sets, limit)
    t1 = time.time()
    pk = {}
    for A in sets:
        for x in A[:-1]:
            if x not in pk:
                pk[x] = g7f_core.packable(tuple(factor_list(x)), M, T6, 2)
    # candidate 6-subsets and their multiplicity
    cnt = collections.Counter()
    cands = []
    for A in sets:
        c = [tuple(y for y in A if y != x) for x in A[:-1] if pk[x]]
        cands.append(c)
        cnt.update(c)
    win = Win(T6, cap)
    dec = {}
    cert = 0
    rest = []
    nodes = 0
    with open(prefix + '.p6.txt', 'a') as fp:
        for A, c in zip(sets, cands):
            ok = False
            for X in sorted(c, key=lambda X: (X not in dec or dec[X] != 'OK', -cnt[X])):
                if X not in dec:
                    st, nd, dt = win.check(X)
                    dec[X] = st
                    nodes += nd
                    fp.write('X %s %s %d %.4f\n' % (' '.join(map(str, X)), st, nd, dt))
                if dec[X] == 'OK':
                    ok = True
                    break
            if ok:
                cert += 1
            else:
                rest.append(A)
    win.close()
    with open(prefix + '.rest.txt', 'a') as fr:
        for A in rest:
            fr.write('R %d %s\n' % (M, ' '.join(map(str, A))))
    t2 = time.time()
    st = collections.Counter(dec.values())
    with open(prefix + '.log.txt', 'a') as fl:
        fl.write('%s\n' % census)
        fl.write('M %d sets %d%s certified %d rest %d six_sets_decided %d %s nodes %d stage1 %.1f peel %.1f\n' % (
            M, len(sets), '' if limit is None else ' (sample seed %s)' % seed, cert, len(rest), len(dec),
            ' '.join('%s %d' % kv for kv in sorted(st.items())), nodes, t1 - t0, t2 - t1))
    return cert, rest


if __name__ == '__main__':
    a = sys.argv[1:]
    M, prefix = int(a[0]), a[1]
    T6 = int(a[a.index('--T6') + 1]) if '--T6' in a else 7
    limit = int(a[a.index('--limit') + 1]) if '--limit' in a else None
    seed = int(a[a.index('--seed') + 1]) if '--seed' in a else 1
    cap = int(a[a.index('--cap') + 1]) if '--cap' in a else None
    run(M, prefix, T6, limit, seed, cap)
