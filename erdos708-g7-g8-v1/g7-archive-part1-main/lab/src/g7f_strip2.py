"""Stage 2 for the g(7) finite range by maximal products, free-prime stripping and a core cache
shared across M (notes/g7-range440-2026-11-claude.md, §2-§4).

  python3 src/g7f_strip2.py MLO MHI OUTPREFIX [--T 9] [--deadline SEC] [--sched 11,17,23]
  python3 src/g7f_strip2.py --check OUTPREFIX [MLO MHI]

Lemmas (proved in the note, §2):
  Lemma LCM  h(A, I) depends on A only through P = prod A and is monotone under divisibility.
  Lemma PD   for a demand v satisfying (K) on windows of length M and w | v made of k prime units:
             max_I h(v, I) <= max_I h(v / w, I) + k      (w as k free W' pieces).
  Lemma WL   max over windows of length M of h(D, .) is nonincreasing in M (a window of length
             M' >= M contains one of length M).
  Stage 2    g7f_window (refereed: Lemmas R, MF, BB) in demand mode decides max_I h(D, I) <= t
             on windows of length M0 for a demand D satisfying (K) at M0.  Every query here is
             run at the current M with D | (a residue product of R(M)), so (K) holds.

Per composite M in [MLO, MHI]: R(M) = `g7f_enum M M --keepS` (stage 1, unchanged); V = the
divisibility-maximal products.  For P0 in the schedule, then P0 = infinity: core(v) = v on primes
< P0, k = units of v on primes >= P0, t = T - k; v is certified if some cached OK (c', t', M0) has
core(v) <= c', t' <= t, M0 <= M; else the query "max h(core(v)) <= t at length M" is run (unless a
FAIL at this M already decides it) and cached.  Unresolved v are BAD (a residue set whose max
h_cap may exceed T: exact re-check needed).

Files (append mode, so a range can be run in chunks with --resume implied by reading
OUTPREFIX.cert.txt at start):
  OUTPREFIX.cert.txt  "K id M0 t p e p e ..."   max over windows of length M0 of h(core) <= t (OK of
                                                 g7f_window t at length M0);
                      "V M id P0 p e p e ..."   maximal product v of R(M), certified by core id.
  OUTPREFIX.log.txt   stage-1 census line and a summary line per M; "BAD ..." lines; and
                      "# COMPLETED M in [a, b]" per invocation.
--check: recomputes R(M) and verifies by integer arithmetic only that every residue product is
<= some V line of that M which is valid (core(v) <= core id, M0 <= M, t + k <= T).
"""
import sys, os, time, collections
import numpy as np
import g7f_lcm as g

GP = [p for p in range(2, 450) if all(p % q for q in range(2, int(p ** 0.5) + 1))]
GI = {p: i for i, p in enumerate(GP)}
NG = len(GP)


def gvec(d):
    v = np.zeros(NG, dtype=np.int16)
    for p, e in d.items():
        v[GI[p]] = e
    return v


def fmt(d):
    return ' '.join('%d %d' % (p, e) for p, e in sorted(d.items()) if e)


class Cache:
    def __init__(self):
        self.rows = collections.defaultdict(list)   # t -> list of (gvec, M0, id)
        self.arr = {}                                # t -> (stacked array, M0 array, ids) (lazy)
        self.n = 0

    def add(self, cid, M0, t, d):
        self.rows[t].append((gvec(d), M0, cid))
        self.arr.pop(t, None)
        self.n = max(self.n, cid + 1)

    def find(self, d, t, M):
        c = gvec(d)
        for tt in sorted(k for k in self.rows if k <= t):
            if tt not in self.arr:
                R = self.rows[tt]
                self.arr[tt] = (np.stack([r[0] for r in R]), np.array([r[1] for r in R]), [r[2] for r in R])
                A, M0s, ids = self.arr[tt]
            A, M0s, ids = self.arr[tt]
            hit = np.nonzero(np.all(A >= c, axis=1) & (M0s <= M))[0]
            if len(hit):
                return ids[hit[0]]
        return None


class Decider:
    def __init__(self):
        self.w = {}

    def ok(self, M, d, t):
        if t not in self.w:
            self.w[t] = g.Win(t)
        ps = sorted(d)
        st, nd, out = self.w[t].check(M, ps, tuple(d[p] for p in ps))
        return st, nd

    def close(self):
        for w in self.w.values():
            w.close()


def certify_M(M, sched, T, dec, cache, fc, fl):
    t0 = time.time()
    sets, census = g.residue(M, ['--keepS'])
    t1 = time.time()
    if not sets:
        fl.write('%s\nM %d residue 0\n' % (census, M))
        fl.flush()
        return True
    primes = sorted({p for A in sets for a in A for p in g.factor(a)})
    vecs = set(g.vec_of(A, primes) for A in sets)
    nres = len(sets)
    del sets
    V = [{p: e for p, e in zip(primes, v) if e} for v in g.maximal(vecs)]
    t2 = time.time()
    fails = collections.defaultdict(list)   # t -> list of gvec with max h > t at this M
    stats = collections.Counter()
    nodes = 0
    todo = V
    lines = []
    for P0 in list(sched) + [10 ** 9]:
        if not todo:
            break
        tag = 'inf' if P0 > 10 ** 8 else str(P0)
        reqs = []
        for v in todo:
            core = {p: e for p, e in v.items() if p < P0}
            k = sum(e for p, e in v.items() if p >= P0)
            reqs.append((v, core, T - k))
        reqs.sort(key=lambda r: (r[2], -sum(r[1].values())))
        nxt = []
        for v, core, t in reqs:
            if t < 1 or not core:
                nxt.append(v)
                continue
            cid = cache.find(core, t, M)
            if cid is None:
                c = gvec(core)
                if any(fails[tt] and np.any(np.all(c >= np.stack(fails[tt]), axis=1)) for tt in range(t, T + 1)):
                    stats['inferredFAIL_' + tag] += 1
                    nxt.append(v)
                    continue
                res, nd = dec.ok(M, core, t)
                nodes += nd
                stats['q%s_%s' % (tag, res)] += 1
                if res == 'OK':
                    cid = cache.n
                    cache.add(cid, M, t, core)
                    fc.write('K %d %d %d %s\n' % (cid, M, t, fmt(core)))
                elif res == 'FAIL':
                    fails[t].append(c)
            if cid is None:
                nxt.append(v)
                continue
            lines.append('V %d %d %d %s' % (M, cid, P0, fmt(v)))
            stats['cert_' + tag] += 1
        todo = nxt
    t3 = time.time()
    for L in lines:
        fc.write(L + '\n')
    fc.flush()
    fl.write('%s\n' % census)
    fl.write('M %d residue %d distinctP %d maximalP %d bad %d nodes %d %s stage1 %.1f prep %.1f stage2 %.1f wall %.1f\n' % (
        M, nres, len(vecs), len(V), len(todo), nodes, ' '.join('%s %d' % kv for kv in sorted(stats.items())),
        t1 - t0, t2 - t1, t3 - t2, t3 - t0))
    for v in todo:
        fl.write('BAD %d %s\n' % (M, fmt(v)))
    fl.flush()
    return not todo


def load_cert(prefix):
    K, Vl = {}, collections.defaultdict(list)
    if not os.path.exists(prefix + '.cert.txt'):
        return K, Vl
    for line in open(prefix + '.cert.txt'):
        t = line.split()
        if not t:
            continue
        if t[0] == 'K':
            K[int(t[1])] = (int(t[2]), int(t[3]), {int(t[i]): int(t[i + 1]) for i in range(4, len(t), 2)})
        elif t[0] == 'V':
            Vl[int(t[1])].append((int(t[2]), int(t[3]), {int(t[i]): int(t[i + 1]) for i in range(4, len(t), 2)}))
    return K, Vl


def check(prefix, T=9, Mlo=None, Mhi=None):
    K, Vl = load_cert(prefix)
    allok = True
    Ms = sorted(Vl)
    if Mlo is not None:
        Ms = [M for M in range(Mlo, Mhi + 1) if M >= 4 and any(M % q == 0 for q in range(2, int(M ** 0.5) + 1))]
    tot = 0
    for M in Ms:
        good, badv = [], 0
        for cid, P0, v in Vl.get(M, []):
            M0, t, core = K[cid]
            c = {p: e for p, e in v.items() if p < P0}
            k = sum(e for p, e in v.items() if p >= P0)
            if M0 <= M and t + k <= T and all(core.get(p, 0) >= e for p, e in c.items()):
                good.append(gvec(v))
            else:
                badv += 1
        sets, census = g.residue(M, ['--keepS'])
        G = np.stack(good) if good else np.zeros((0, NG), dtype=np.int16)
        unc = 0
        dist = set()
        for A in sets:
            f = collections.Counter()
            for a in A:
                f.update(g.factor(a))
            dist.add(tuple(sorted(f.items())))
        for d in dist:
            if not len(G) or not np.any(np.all(G >= gvec(dict(d)), axis=1)):
                unc += 1
        tot += len(sets)
        print('M %d residue %d distinctP %d Vlines %d invalid %d uncovered %d' % (M, len(sets), len(dist), len(Vl.get(M, [])), badv, unc), flush=True)
        allok &= unc == 0 and badv == 0
    print('total residue %d verdict %s' % (tot, 'ALL CERTIFIED' if allok else 'NOT CERTIFIED'))
    return allok


if __name__ == '__main__':
    a = sys.argv[1:]
    if a[0] == '--check':
        if len(a) >= 4:
            sys.exit(0 if check(a[1], Mlo=int(a[2]), Mhi=int(a[3])) else 1)
        sys.exit(0 if check(a[1]) else 1)
    Mlo, Mhi, prefix = int(a[0]), int(a[1]), a[2]
    T = int(a[a.index('--T') + 1]) if '--T' in a else 9
    deadline = float(a[a.index('--deadline') + 1]) if '--deadline' in a else 1e18
    sched = [int(x) for x in a[a.index('--sched') + 1].split(',')] if '--sched' in a else [11, 17, 23]
    cache = Cache()
    K, _ = load_cert(prefix)
    for cid, (M0, t, core) in sorted(K.items()):
        if t <= T:
            cache.add(cid, M0, t, core)
    start = time.time()
    dec = Decider()
    allok, Mdone = True, Mlo - 1
    with open(prefix + '.cert.txt', 'a') as fc, open(prefix + '.log.txt', 'a') as fl:
        fl.write('# g7f_strip2 MLO=%d MHI=%d T=%d sched=%s cached_cores=%d start %s\n' % (
            Mlo, Mhi, T, sched, len(K), time.strftime('%Y-%m-%d %H:%M:%S UTC', time.gmtime())))
        fl.flush()
        for M in range(Mlo, Mhi + 1):
            if time.time() - start > deadline:
                break
            if M >= 4 and any(M % q == 0 for q in range(2, int(M ** 0.5) + 1)):
                allok &= certify_M(M, sched, T, dec, cache, fc, fl)
            Mdone = M
        fl.write('# COMPLETED M in [%d,%d]%s\n' % (Mlo, Mdone, '' if Mdone == Mhi else ' ONLY (deadline; requested [%d,%d])' % (Mlo, Mhi)))
    dec.close()
    sys.exit(0 if allok else 1)
