"""Stage 2 by maximal products and free-prime stripping (notes/g7-range440-2026-11-claude.md).

  python3 src/g7f_strip.py MLO MHI OUTPREFIX [--T 9] [--deadline SEC] [--sched 11,13,17,...]
  python3 src/g7f_strip.py --check OUTPREFIX

Lemmas used (all in the note, §2):
  Lemma LCM  [proved]  h(A, I) depends on A only through P = prod A and is monotone under
             divisibility; so certifying the divisibility-maximal products of R(M) certifies R(M).
  Lemma PD   [proved]  (peel of a sub-demand) for demands w | v with v satisfying (K):
             h(v, I) <= h(v / w, I) + k_W'(w; h(v / w, I)).  With w = the part of v on primes
             p >= P0 (k_L prime units, each a free W' piece) this gives
             max_I h(v, I) <= max_I h(core, I) + k_L,   core = the part of v on primes p < P0.
  Stage 2    the refereed exact B&B (g7f_window, Lemmas R, MF, BB) decides "max_I h(D, I) <= t" for
             a demand D (demand-mode input; capped valuations, so OK is a proof of h <= t).

For each composite M in [MLO, MHI]: stage 1 (g7f_enum M M --keepS) -> distinct products ->
maximal products V.  For v in V, for P0 in the schedule (then P0 = infinity, i.e. v itself):
k_L = units of v on primes >= P0, t = T - k_L; if t >= 1, ask "max h(core) <= t?" (memoised per
core; an OK at t answers every t' >= t, a FAIL at t every t' <= t).  The first OK certifies v.
If no step certifies v, v is reported BAD (then a set of R(M) may have h_cap > T: exact re-check).

Output OUTPREFIX.cert.txt: per M, the certified cores "K M t p e p e ..." (max h(core) <= t, from an
OK of g7f_window t) and, per maximal product, "V M j p e ... " meaning v is certified by core line j
with k_L = units of v outside the core.  OUTPREFIX.log.txt: one line per M with counts and times,
then "# COMPLETED M in [MLO, Mdone]".
--check re-runs stage 1 and verifies, with integer arithmetic only, that every residue product
divides some V line whose core line has t + k_L <= T and core = V restricted to the core's primes.
"""
import sys, os, time, collections, subprocess
import g7f_lcm as g

SAMPLE = 0   # --sample N: measurement only (certifies nothing about R(M))
PRIMES_ALL = [p for p in range(2, 450) if all(p % q for q in range(2, int(p ** 0.5) + 1))]


class Decider:
    """persistent g7f_window processes, one per threshold t (demand mode)."""

    def __init__(self):
        self.w = {}

    def ok(self, M, primes, core, t):
        if t not in self.w:
            self.w[t] = g.Win(t)
        st, nd, out = self.w[t].check(M, primes, core)
        return st, nd

    def close(self):
        for w in self.w.values():
            w.close()


def dominated_by(c, arr):
    """True iff c <= some row of arr (componentwise)."""
    import numpy as np
    return len(arr) > 0 and bool(np.any(np.all(np.asarray(arr) >= np.asarray(c), axis=1)))


def certify_vectors(M, primes, V, sched, T, dec):
    """Certify max_I h(v, I) <= T for every exponent vector v in V (window length M), by Lemma PD
    (strip the units on primes >= P0 as free W' pieces) and exact stage-2 queries on the cores.
    Queries are answered from earlier ones where monotonicity decides them:
      OK at (c', t')   =>  max h(c) <= t for every c <= c', t >= t'   (Lemma LCM)
      FAIL at (c', t') =>  max h(c) >  t for every c >= c', t <= t'.
    Returns (lines, bad, stats, nodes, ncores)."""
    import numpy as np
    steps = list(sched) + [10 ** 9]
    oks = collections.defaultdict(list)    # t' -> list of cores c' with max h(c') <= t'
    fails = collections.defaultdict(list)  # t' -> list of cores c' with max h(c') > t'
    klines, lines = {}, []
    stats = collections.Counter()
    nodes = 0
    todo = list(V)
    for P0 in steps:
        if not todo:
            break
        reqs = []
        for v in todo:
            core = tuple(e if p < P0 else 0 for p, e in zip(primes, v))
            kL = sum(e for p, e in zip(primes, v) if p >= P0)
            reqs.append((v, core, T - kL))
        # dominators first: t ascending, then larger cores first
        reqs.sort(key=lambda r: (r[2], -sum(r[1])))
        nxt = []
        for v, core, t in reqs:
            if t < 1 or not any(core):
                nxt.append(v)
                continue
            cert = None
            for tt in range(1, t + 1):
                arr = oks.get(tt)
                if arr and dominated_by(core, arr):
                    row = [c for c in arr if all(a <= b for a, b in zip(core, c))][0]
                    cert = (row, tt)
                    break
            if cert is None:
                if any(fails.get(tt) and dominated_by(tuple(-x for x in core), [tuple(-x for x in c) for c in fails[tt]])
                       for tt in range(t, T + 1)):
                    nxt.append(v)
                    stats['inferred_FAIL'] += 1
                    continue
                res, nd = dec.ok(M, primes, core, t)
                nodes += nd
                stats['q_%s_%s' % ('inf' if P0 > 10 ** 8 else P0, res)] += 1
                if res == 'OK':
                    oks[t].append(core)
                    cert = (core, t)
                elif res == 'FAIL':
                    fails[t].append(core)
            if cert is None:
                nxt.append(v)
                continue
            key = cert
            if key not in klines:
                klines[key] = len(klines)
                lines.append('K %d %d %s' % (M, key[1], ' '.join('%d %d' % (p, e) for p, e in zip(primes, key[0]) if e)))
            lines.append('V %d %d %d %s' % (M, klines[key], P0, ' '.join('%d %d' % (p, e) for p, e in zip(primes, v) if e)))
            stats['cert_P0_%s' % ('inf' if P0 > 10 ** 8 else P0)] += 1
        todo = nxt
    return lines, todo, stats, nodes, len(klines)


def certify_M(M, sched, T, dec, fc, fl):
    t0 = time.time()
    sets, census = g.residue(M, ['--keepS'])
    t1 = time.time()
    if not sets:
        fl.write('%s\nM %d residue 0\n' % (census, M))
        return True
    primes = sorted({p for A in sets for a in A for p in g.factor(a)})
    vecs = set(g.vec_of(A, primes) for A in sets)
    nres = len(sets)
    del sets
    V = g.maximal(vecs)
    if SAMPLE:
        import random
        V = random.Random(1).sample(V, min(SAMPLE, len(V)))
    t2 = time.time()
    lines, bad, stats, nodes, nk = certify_vectors(M, primes, V, sched, T, dec)
    t3 = time.time()
    for L in lines:
        fc.write(L + '\n')
    fc.flush()
    fl.write('%s\n' % census)
    fl.write('M %d residue %d distinctP %d maximalP %d cores %d bad %d nodes %d %s stage1 %.1f prep %.1f stage2 %.1f wall %.1f\n' % (
        M, nres, len(vecs), len(V), nk, len(bad), nodes,
        ' '.join('%s %d' % kv for kv in sorted(stats.items())), t1 - t0, t2 - t1, t3 - t2, t3 - t0))
    for v in bad:
        fl.write('BAD %d %s\n' % (M, ' '.join('%d %d' % (p, e) for p, e in zip(primes, v) if e)))
    fl.flush()
    return not bad


def check(prefix, T=9):
    K, Vl = {}, collections.defaultdict(list)
    for line in open(prefix + '.cert.txt'):
        t = line.split()
        if t[0] == 'K':
            M = int(t[1])
            K.setdefault(M, []).append((int(t[2]), {int(t[i]): int(t[i + 1]) for i in range(3, len(t), 2)}))
        elif t[0] == 'V':
            M, j, P0 = int(t[1]), int(t[2]), int(t[3])
            Vl[M].append((j, P0, {int(t[i]): int(t[i + 1]) for i in range(4, len(t), 2)}))
    allok = True
    for M in sorted(set(K) | set(Vl)):
        good = []
        badv = 0
        for j, P0, v in Vl[M]:
            tt, core = K[M][j]
            # Lemma PD: c = v on primes < P0 must be <= the certified core (Lemma LCM), and
            # t + (units of v on primes >= P0) <= T
            c = {p: e for p, e in v.items() if p < P0}
            okc = all(core.get(p, 0) >= e for p, e in c.items())
            kL = sum(e for p, e in v.items() if p >= P0)
            if okc and tt + kL <= T:
                good.append(v)
            else:
                badv += 1
        sets, census = g.residue(M, ['--keepS'])
        import numpy as np
        primes = sorted({p for A in sets for a in A for p in g.factor(a)} | {p for v in good for p in v})
        gi = {p: i for i, p in enumerate(primes)}
        G = np.zeros((len(good), len(primes)), dtype=np.int16)
        for r, v in enumerate(good):
            for p, e in v.items():
                G[r, gi[p]] = e
        unc = 0
        for vv in set(g.vec_of(A, primes) for A in sets):
            if not len(good) or not np.any(np.all(G >= np.array(vv, dtype=np.int16), axis=1)):
                unc += 1
        print('M %d residue %d maximal_lines %d invalid_lines %d uncovered %d' % (M, len(sets), len(Vl[M]), badv, unc), flush=True)
        allok &= unc == 0 and badv == 0
    print('verdict', 'ALL COVERED' if allok else 'NOT COVERED')
    return allok


if __name__ == '__main__':
    a = sys.argv[1:]
    if a[0] == '--check':
        sys.exit(0 if check(a[1]) else 1)
    Mlo, Mhi, prefix = int(a[0]), int(a[1]), a[2]
    T = int(a[a.index('--T') + 1]) if '--T' in a else 9
    deadline = float(a[a.index('--deadline') + 1]) if '--deadline' in a else 1e18
    sched = [int(x) for x in a[a.index('--sched') + 1].split(',')] if '--sched' in a else [11, 17, 23, 31, 41]
    if '--sample' in a:
        SAMPLE = int(a[a.index('--sample') + 1])
    start = time.time()
    D = Decider()
    allok, Mdone = True, Mlo - 1
    with open(prefix + '.cert.txt', 'a') as fc, open(prefix + '.log.txt', 'a') as fl:
        fl.write('# g7f_strip MLO=%d MHI=%d T=%d sched=%s\n' % (Mlo, Mhi, T, sched))
        for M in range(Mlo, Mhi + 1):
            if time.time() - start > deadline:
                break
            if M < 4 or all(M % q for q in range(2, int(M ** 0.5) + 1)):
                Mdone = M
                continue
            allok &= certify_M(M, sched, T, D, fc, fl)
            Mdone = M
        fl.write('# COMPLETED M in [%d,%d]%s\n' % (Mlo, Mdone, '' if Mdone == Mhi else ' ONLY (deadline; requested [%d,%d])' % (Mlo, Mhi)))
    D.close()
    sys.exit(0 if allok else 1)
