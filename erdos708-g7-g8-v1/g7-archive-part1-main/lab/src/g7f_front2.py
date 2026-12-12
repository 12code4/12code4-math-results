"""Refined set-free frontier for g(7) at one M (notes/g7-frontier-2026-11-claude.md, Theorem F2).

  python3 src/g7f_front2.py sizes M PF                      frontier size only
  python3 src/g7f_front2.py run MLO MHI OUTPREFIX [--PF 23] [--sched 11,17,23] [--T 9]
                                [--deadline SEC] [--hard SEC] [--cap NODES] [--seed-cert PREFIX]
     --deadline: no new M is started after SEC s; --hard (default 2700): stop inside an M.
     sched tokens: "11" = level P0 = 11 with uncapped stage 2, "11c" = with node cap --cap.
  python3 src/g7f_front2.py --check OUTPREFIX MLO MHI [--PF 23]

Theorem F (notes/g7-range440-2026-11-claude.md §5) with one more level of refinement.
The family A(M) (7-sets with max M allowed by Lemma A (a), (b), (e) and the pair peel with M) is
summarised by the Pareto frontier F of the *fine* vectors
      phi(A) = (e_p(prod A) for primes p < PF ;  k_PF(A) = # prime factors >= PF, with multiplicity)
(0/1 knapsack DP over the pool, exact Pareto pruning; a frontier point is phi of an actual A).
For P0 <= PF the coarse pair (core_P0(A), k_P0(A)) is a monotone linear image pi_P0(phi(A)), so
every A in A(M) is dominated, at every level P0 of the schedule at once, by one fine point f.
A fine point f is certified as soon as for SOME P0 in the schedule a stage-2 OK
"H_M0(c') <= t'" with pi_P0(f).core <= c', t' + pi_P0(f).k <= T, M0 <= M is known (Lemmas LCM,
PD, WL).  Levels: P0 = 11 on Pareto(pi_11(F)) (= the Theorem F frontier), then P0 = 17 on the
fine points still open, then P0 = 23, ...  Each query is a core of an actual A in A(M), so (K) holds
at M, as Stage 2's W' bound needs.  An open fine point after the last level is BAD (M not closed).

Files (append mode; the K lines are a core cache shared across M, compatible with g7f_strip2):
  OUTPREFIX.cert.txt   "K id M0 t p e ..."  : stage-2 OK, max_{|I| = M0} h(core, I) <= t
                       "F M id P0 v_1 ... v_r k" : fine frontier point of M (primes < PF in
                                              order, then k_PF), certified by core id at level P0
  OUTPREFIX.log.txt    one line per M; "BAD M ..." lines; "# COMPLETED ..." per invocation.
--check recomputes the frontier of each M from scratch and verifies by integer arithmetic that
every fine point has a valid F line (core <= K core, M0 <= M, t + k <= T).
"""
import sys, os, time, collections
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import g7f_core
import g7f_lcm as g
from g7f_front import pool_of


STOP_AT = [float('inf')]   # wall-clock limit for one invocation (checked before every query)


class Deadline(Exception):
    pass


def is_composite(M):
    return M >= 4 and not g7f_core.isprime(M)


HERE = os.path.dirname(os.path.abspath(__file__))


def pareto(states):
    """maximal elements (componentwise order) of an iterable of equal-length int tuples (C helper)."""
    import subprocess
    S = sorted(set(states))
    if len(S) <= 1:
        return S
    inp = '%d %d\n' % (len(S[0]), len(S)) + '\n'.join(' '.join(map(str, x)) for x in S) + '\n'
    out = subprocess.run([os.path.join(HERE, 'g7f_front2'), '--pareto'], input=inp, stdout=subprocess.PIPE,
                         text=True, check=True).stdout.split('\n')
    fin = [tuple(int(x) for x in L.split()) for L in out if L and not L.startswith('END')]
    assert out[len(fin)] == 'END %d' % len(fin)
    return sorted(fin)


def pareto_py(states):
    """maximal elements (componentwise order) of an iterable of equal-length int tuples."""
    S = sorted(set(states), key=lambda s: -sum(s))
    if not S:
        return []
    arr = np.array(S, dtype=np.int16)
    sums = arr.sum(axis=1)
    keep = np.empty_like(arr)
    nk = 0
    out = []
    B = 64
    for b0 in range(0, len(S), B):
        blk = arr[b0:b0 + B]
        if nk:
            dom = np.zeros(len(blk), dtype=bool)
            K = keep[:nk]
            for c0 in range(0, nk, 4096):
                dom |= np.all(K[c0:c0 + 4096, None, :] >= blk[None, :, :], axis=2).any(axis=0)
        else:
            dom = np.zeros(len(blk), dtype=bool)
        # within the block: i is dominated by a distinct j (vectors are distinct)
        inner = np.all(blk[:, None, :] >= blk[None, :, :], axis=2)
        np.fill_diagonal(inner, False)
        dom |= inner.any(axis=0)
        for i in np.nonzero(~dom)[0]:
            keep[nk] = blk[i]
            nk += 1
            out.append(S[b0 + i])
    return out


def fine_frontier(M, PF, pool=None, use_c=True, l2=True):
    """(small primes, pool, frontier); the DP runs in ./g7f_front2 (C) unless use_c is False."""
    small = [p for p in range(2, PF) if g7f_core.isprime(p)]

    def ck(d):
        f = collections.Counter(g7f_core.plist(d))
        return tuple(f.get(p, 0) for p in small) + (sum(e for p, e in f.items() if p >= PF),)
    if pool is None:
        pool = pool_of(M)
    if use_c:
        import subprocess
        inp = ['R 6', '%d %d' % (len(small) + 1, len(pool))]
        inp += ['%d %s' % (1 if l2 and 7 * d <= M else 0, ' '.join(map(str, ck(d)))) for d in pool]
        inp.append(' '.join(map(str, ck(M))))
        out = subprocess.run([os.path.join(os.path.dirname(os.path.abspath(__file__)), 'g7f_front2')],
                             input='\n'.join(inp) + '\n', stdout=subprocess.PIPE, text=True, check=True).stdout.split('\n')
        fin = [tuple(int(x) for x in L.split()) for L in out if L and not L.startswith('END')]
        assert out[len(fin)] == 'END %d' % len(fin)
        return small, pool, sorted(fin)
    zero = tuple([0] * (len(small) + 1))
    st = {(0, 0): [zero]}
    for d in pool:
        low = 1 if l2 and 7 * d <= M else 0
        v = ck(d)
        for j in range(5, -1, -1):
            for l0 in (0, 1):
                if (j, l0) not in st:
                    continue
                l1 = l0 + low
                if l1 > 1:
                    continue
                new = [tuple(a + b for a, b in zip(s, v)) for s in st[(j, l0)]]
                st[(j + 1, l1)] = pareto_py(st.get((j + 1, l1), []) + new)
    vm = ck(M)
    fin = pareto_py([tuple(a + b for a, b in zip(s, vm)) for l in (0, 1) for s in st.get((6, l), [])])
    return small, pool, sorted(fin)


def proj(f, small, P0):
    """(core dict on primes < P0, k_P0) of a fine point f (requires P0 <= PF)."""
    core = {p: e for p, e in zip(small, f[:-1]) if p < P0 and e}
    k = f[-1] + sum(e for p, e in zip(small, f[:-1]) if p >= P0)
    return core, k


def certify_M(M, PF, sched, T, dec, cache, fc, fl, cap, pool=None, l2=True):
    """pool / l2 are for the soundness tests only (a custom pool, and no L2 restriction)."""
    import g7f_strip2 as s2
    t0 = time.time()
    small, pool, F = fine_frontier(M, PF, pool=pool, l2=l2)
    t1 = time.time()
    stats = collections.Counter()
    nodes = 0
    todo = list(F)
    lines = []
    fails = collections.defaultdict(list)    # t -> gvecs c with H_M(c) > t (a FAIL at this M)
    capped_q = set()                          # (core, t) that hit the node cap at this M
    for li, (P0, capped) in enumerate(sched):
        if not todo:
            break
        reqs = {}
        for f in todo:
            core, k = proj(f, small, P0)
            key = tuple(sorted(core.items())), k
            reqs.setdefault(key, []).append(f)
        # Layers: look every requirement up in the core cache; query the Pareto-maximal open ones
        # (largest first); requirements covered by a new OK are then resolved.  At levels before
        # the last only one layer is queried (the rest moves on to the next, finer level); at the
        # last level, layers are peeled until every requirement is resolved or itself FAILed.
        keys = list(reqs)
        pr = [p for p in small if p < P0]
        kv = [tuple(dict(c).get(p, 0) for p in pr) + (k,) for c, k in keys]
        last = li == len(sched) - 1
        tag = '%d%s' % (P0, 'c' if capped else '')
        res_of = {}
        openi = []
        for i, (cs, k) in enumerate(keys):
            t = T - k
            if not cs:
                if t >= 0:
                    res_of[i] = -1          # empty core: H(1) = 0 <= t (Lemma PD with C = 1)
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
            mx = set(pareto([kv[i] for i in cand]))
            layer = sorted([i for i in cand if kv[i] in mx], key=lambda i: (T - keys[i][1], -sum(kv[i][:-1])))
            new_ok = []
            for i in layer:
                tried.add(i)
                core = dict(keys[i][0])
                t = T - keys[i][1]
                c = s2.gvec(core)
                if any(t >= t2 and np.all(c2 >= c) for c2, t2, _ in new_ok):
                    continue                # covered by an OK of this layer (resolved below)
                if any(fails[tt] and np.any(np.all(c >= np.stack(fails[tt]), axis=1)) for tt in range(t, T + 1)):
                    stats['infFAIL_' + tag] += 1
                    continue
                if capped and (keys[i][0], t) in capped_q:
                    continue
                if time.time() > STOP_AT[0]:
                    raise Deadline()
                r, nd = dec.ok(M, core, t, capped)
                nodes += nd
                stats['q%s_%s' % (tag, r)] += 1
                if r == 'CAP':
                    capped_q.add((keys[i][0], t))
                if r == 'OK':
                    cid = cache.n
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
                nxt.extend(reqs[keys[i]])
                continue
            for f in reqs[keys[i]]:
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
    K, Fl = {}, collections.defaultdict(list)
    if os.path.exists(prefix + '.cert.txt'):
        for line in open(prefix + '.cert.txt'):
            t = line.split()
            if not t:
                continue
            if t[0] == 'K':
                K[int(t[1])] = (int(t[2]), int(t[3]), {int(t[i]): int(t[i + 1]) for i in range(4, len(t), 2)})
            elif t[0] == 'F':
                Fl[int(t[1])].append((int(t[2]), int(t[3]), tuple(int(x) for x in t[4:])))
    return K, Fl


def check(prefix, Mlo, Mhi, PF, T=9, seed=None):
    K, Fl = load(prefix)
    if seed:
        K2, _ = load(seed)
        for cid, v in K2.items():
            assert cid not in K or K[cid] == v
            K[cid] = v
    allok = True
    for M in range(Mlo, Mhi + 1):
        if not is_composite(M):
            continue
        small, pool, F = fine_frontier(M, PF)
        cert = {}
        bad = 0
        for cid, P0, f in Fl.get(M, []):
            core, k = proj(f, small, P0)
            if cid == -1:
                ok = (not core) and k <= T
            else:
                M0, t, kc = K[cid]
                ok = M0 <= M and t + k <= T and all(kc.get(p, 0) >= e for p, e in core.items())
            if ok:
                cert[f] = True
            else:
                bad += 1
        unc = sum(1 for f in F if f not in cert)
        print('M %d fine %d Flines %d invalid %d uncovered %d' % (M, len(F), len(Fl.get(M, [])), bad, unc), flush=True)
        allok &= unc == 0 and bad == 0
    print('verdict', 'ALL CERTIFIED' if allok else 'NOT CERTIFIED')
    return allok


def opt(a, name, default, conv):
    return conv(a[a.index(name) + 1]) if name in a else default


if __name__ == '__main__':
    a = sys.argv[1:]
    if a[0] == 'sizes':
        M, PF = int(a[1]), int(a[2])
        t0 = time.time()
        small, pool, F = fine_frontier(M, PF)
        print('M %d PF %d pool %d fine %d time %.1f' % (M, PF, len(pool), len(F), time.time() - t0))
        for P0 in [11, 13, 17, 19, 23, 29]:
            if P0 > PF:
                break
            pr = [p for p in small if p < P0]
            pts = pareto([tuple(dict(proj(f, small, P0)[0]).get(p, 0) for p in pr) + (proj(f, small, P0)[1],) for f in F])
            print('  P0 %d coarse frontier %d' % (P0, len(pts)))
        sys.exit(0)
    if a[0] == '--check':
        sys.exit(0 if check(a[1], int(a[2]), int(a[3]), opt(a, '--PF', 23, int), seed=opt(a, '--seed-cert', None, str)) else 1)
    import g7f_strip2 as s2
    Mlo, Mhi, prefix = int(a[1]), int(a[2]), a[3]
    PF = opt(a, '--PF', 23, int)
    T = opt(a, '--T', 9, int)
    deadline = opt(a, '--deadline', 1e18, float)
    cap = opt(a, '--cap', None, int)
    # schedule tokens: "11" (uncapped stage 2) or "11c" (stage 2 with node cap --cap; CAP = open)
    sched = [(int(x.rstrip('c')), x.endswith('c')) for x in opt(a, '--sched', '11,17,23', str).split(',')]
    assert all(P0 <= PF for P0, _ in sched)
    cache = s2.Cache()
    K, _ = load(prefix)
    seed = opt(a, '--seed-cert', None, str)
    if seed:
        Ks, _ = load(seed)
        for cid, v in Ks.items():
            assert cid not in K or K[cid] == v
        K.update(Ks)
    for cid, (M0, t, core) in sorted(K.items()):
        if t <= T:
            cache.add(cid, M0, t, core)

    class Dec(s2.Decider):
        def ok(self, M, d, t, capped=False):
            key = (t, bool(capped and cap))
            if key not in self.w:
                self.w[key] = g.Win(t, cap if capped else None)
            ps = sorted(d)
            st, nd, out = self.w[key].check(M, ps, tuple(d[p] for p in ps))
            return st, nd
    dec = Dec()
    start = time.time()
    STOP_AT[0] = start + opt(a, '--hard', 2700, float)
    allok, Mdone = True, Mlo - 1
    with open(prefix + '.cert.txt', 'a') as fc, open(prefix + '.log.txt', 'a') as fl:
        fl.write('# g7f_front2 MLO=%d MHI=%d PF=%d T=%d sched=%s cap=%s cached_cores=%d seed=%s start %s\n' % (
            Mlo, Mhi, PF, T, sched, cap, len(K), seed, time.strftime('%Y-%m-%d %H:%M:%S UTC', time.gmtime())))
        fl.flush()
        for M in range(Mlo, Mhi + 1):
            if time.time() - start > deadline:
                break
            if is_composite(M):
                try:
                    allok &= certify_M(M, PF, sched, T, dec, cache, fc, fl, cap)
                except Deadline:
                    fl.write('# ABORTED M %d at the wall-clock limit (its K lines are valid; M not done)\n' % M)
                    break
            Mdone = M
        fl.write('# COMPLETED M in [%d,%d]%s\n' % (Mlo, Mdone, '' if Mdone == Mhi else ' ONLY (deadline; requested [%d,%d])' % (Mlo, Mhi)))
    dec.close()
    sys.exit(0 if allok else 1)
