#!/usr/bin/env python3
"""low_scope_claude.py -- g(7) on 125 <= M <= 440, scoping lane (Claude Opus 5.5 agent, 2026-11-28).  stdlib only.

Per-M version of Entry 197's search ("MS-style"), adapted to M < 441 (notes/g7-low-scope-2026-11-claude.md):

  * Lemma NF below 441 ("NF-G"): the only M-sensitive input of NF is GS(M; 7) = {} (Entry 194).  For M < 441 the set
    G(M) = GS(M; 7) (computed here exactly with the refereed kap_zk: d <= M with kap_zk(d, 7, M) > 2) has <= 2
    elements, all in {125, 147, 175, 245, 343}.  NF2 then holds for every a not in G(M) (and every b != a);
    NF0, the pair statement, SM hold at every M; NF1, NF2' (for every prime >= 7), NF4, NF5 and the structure
    (7-smooth) x (primes >= 11 below sqrt(7M)) follow as in Entries 193/197 (see the note, section 1).
  * search: all 6-subsets T of Z(M) (candidates not pair packable with M) with T + {M} pairwise non packable, <= 1
    SM-flagged element, NF2' (every prime >= 7 in >= 3 elements; also used as a sound DFS prune), NF0, NF2 for
    a not in G(M).  No seed restriction (the Gamma_2 type DP is not available below 448, so Gamma_2-like sets are
    searched too).
  * every survivor goes to the refereed ZV DP (largeM_nfsample_claude.staged = l3_zv_claude.dp mode 'zv', peel
    stages (), (2,), (2,3), (2,3,4)).  H_ZV <= 9  =>  h <= 9 on every window (Theorem ZV).

modes
  gs MLO MHI                      print G(M) for every M
  run TAG W NW CAP TLIM M1 M2 ... worker W of NW on the listed M (M = W mod NW positions); CPU ledger cap CAP core-s
                                  over results/low_scope_claude/cpu_*.txt; per-M CPU limit TLIM (search + DP)
  range TAG W NW CAP TLIM MLO MHI same on every M in [MLO, MHI], top down
"""
import sys, os, time, glob
from collections import Counter

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import l3_zv_claude as Z
import largeM3_ms_claude as L
import largeM_nfsample_claude as NFS

RES = os.environ.get('LOWSCOPE_RES') or os.path.join(HERE, '..', 'results', 'low_scope_claude')
# low lane 2 (2026-11-28, notes/g7-low2-2026-11-claude.md): resumability / logging options only, the search and the DP
# are unchanged.  All are off by default (old behaviour):
#   LOWSCOPE_RES=dir         results directory (ledger cpu_*.txt, logs, survivor files)
#   LOWSCOPE_SURV_PER_M=1    survivors of M go to surv_<tag>_M<M>.txt (a killed M leaves only its own partial file)
#   LOWSCOPE_STOP_H10=1      at the first survivor with H_ZV >= 10: save it to h10_<tag>_M<M>.txt, stop that M,
#                            verdict OPEN_H10_STOPPED (never SETTLED)
#   LOWSCOPE_PROJ=1          after >= 120 s of DP on >= 1000 sets, if search + projected DP > TLIM: stop the M,
#                            verdict SKIP_EST(<projected s>) (an upper-bound style estimate, memo warms up later)
SURV_PER_M = os.environ.get('LOWSCOPE_SURV_PER_M', '0') == '1'
STOP_H10 = os.environ.get('LOWSCOPE_STOP_H10', '0') == '1'
PROJ = os.environ.get('LOWSCOPE_PROJ', '0') == '1'


def gs7(M):
    """G(M) = GS(M; 7): d in [2, M] not W'-packable at (7, 2), by the refereed kap_zk"""
    return [d for d in range(2, M + 1) if Z.kap_zk(Z.fac(d), 7, M) > 2]


def nf_ok_low(A, M, F, gset):
    """NF0 for every b; NF2 for every a not in G(M) and every b != a (shared parts from the factorisations)"""
    n = len(A)

    def shared(i, excl):
        r = 1
        for p, e in F[i].items():
            if any(p in F[j] for j in range(n) if j != i and j != excl):
                r *= p ** e
        return r
    for i in range(n):
        r = shared(i, -1)
        if r == 1 or L.isprime(r) or r * 9 <= M:
            return 'nf0'
    for a in range(n):
        if A[a] in gset:
            continue
        for i in range(n):
            if i == a:
                continue
            r = shared(i, a)
            if r == 1 or L.isprime(r) or r * 7 <= M:
                return 'nf2'
    return None


class Deadline(Exception):
    pass


def dp_memo(A, Lw, peels, memo, mode='zv'):
    """l3_zv_claude.dp (mode 'zv', base=True) with a cross-set memo: H(S) depends only on the subset S (as a set of
    integers), Lw and the peel family (every quantity in dp's loop body is computed from the elements of S), so values
    are shared between survivor sets of the same M.  The loop body is a verbatim copy of Z.dp; the 'cmp' mode checks
    equality with Z.dp on samples."""
    import itertools
    n = len(A)
    A = sorted(A)
    fa = [Z.fac(a) for a in A]
    H = {0: 0}
    for mask in range(1, 1 << n):
        idx = [i for i in range(n) if mask >> i & 1]
        key = (tuple(A[i] for i in idx), peels)
        v = memo.get(key)
        if v is not None:
            H[mask] = v
            continue
        m = len(idx)
        best = Z.GB[m] if m in Z.GB else Z.INF
        eS = Z.mul([fa[i] for i in idx])
        for i in idx:
            rest = mask & ~(1 << i)
            r = {p: e for p, e in fa[i].items() if any(A[j] % p == 0 for j in idx if j != i)}
            hr = H[rest]
            c = max(1, Z.kap_zk(r, hr, Lw))
            if mode == 'zv' and c > 1:
                c = min(c, max(1, Z.cost_v(r, eS, hr, Lw)))
            best = min(best, hr + c)
        for t in peels:
            if t >= m:
                continue
            for T in itertools.combinations(idx, t):
                rest = mask
                for i in T:
                    rest &= ~(1 << i)
                G = Z.mul([fa[i] for i in T])
                hr = H[rest]
                if hr + 1 >= best:
                    continue
                c = Z.kap_zk(G, hr, Lw)
                if mode == 'zv' and hr + c >= best:
                    c = min(c, Z.cost_v(G, eS, hr, Lw))
                best = min(best, hr + c)
        H[mask] = best
        memo[key] = best
    return H


def staged_memo(A, M, memo):
    """= largeM_nfsample_claude.staged, with dp_memo"""
    full = (1 << len(A)) - 1
    best = 99
    for peels in ((), (2,), (2, 3), (2, 3, 4)):
        best = min(best, dp_memo(A, M, peels, memo)[full])
        if best <= 9:
            return best, len(peels)
    return best, 9


def check_M_low(M, spf, st, out, tlim, t0):
    gset = set(gs7(M))
    eM = L.structured(M, M, spf)
    if eM is None:
        return 'NOSTRUCT', gset
    C = []
    for y in range(M // 7 + 1, M):
        e = L.structured(y, M, spf)
        if e is not None:
            C.append(e)
    Zs = [e for e in C if not L.pack2(e, eM, M)]
    n = len(Zs)
    big = [frozenset(p for p in e.f if p >= 7) for e in Zs]
    bigM = [p for p in eM.f if p >= 7]
    cache = {}

    def nonpack(i, j):
        key = (i, j) if i < j else (j, i)
        v = cache.get(key)
        if v is None:
            v = not L.pack2(Zs[i], Zs[j], M)
            cache[key] = v
        return v
    cnt = Counter(bigM)
    leaves = [0]
    kills = Counter()
    surv = []

    def rec(chosen, cands, smcount):
        k = 6 - len(chosen)
        if k == 0:
            leaves[0] += 1
            if any(c < 3 for c in cnt.values()):          # cannot happen after the prune; kept as a check
                kills['nf2p'] += 1
                return
            A = [Zs[i] for i in chosen] + [eM]
            why = nf_ok_low([e.y for e in A], M, [e.f for e in A], gset)
            if why:
                kills[why] += 1
                return
            surv.append(tuple(sorted(e.y for e in A)))
            return
        if time.process_time() - t0 > tlim:
            raise Deadline
        # sound prune (NF2'): every prime >= 7 already present needs >= 3 carriers; each further element carries
        # at most 2 primes >= 7 (7*11*13 > 440), and the carriers must come from cands
        deficit = [(p, 3 - c) for p, c in cnt.items() if c < 3]
        if sum(d for _, d in deficit) > 2 * k:
            kills['prune_sum'] += 1
            return
        for p, d in deficit:
            if d > k or sum(1 for i in cands if p in big[i]) < d:
                kills['prune_p'] += 1
                return
        for pos, j in enumerate(cands):
            if len(cands) - pos < k:
                break
            sm = smcount + Zs[j].smx
            if sm > 1:
                continue
            nc = [i for i in cands[pos + 1:] if nonpack(j, i)]
            if len(nc) < k - 1:
                continue
            for p in big[j]:
                cnt[p] += 1
            rec(chosen + [j], nc, sm)
            for p in big[j]:
                cnt[p] -= 1
                if cnt[p] == 0:
                    del cnt[p]
    rec([], list(range(n)), eM.smx)
    st['leaves'] += leaves[0]
    out.extend(surv)
    return ('DONE |C|=%d |Z|=%d leaves=%d kills=%s surv=%d' % (
        len(C), n, leaves[0], ','.join('%s:%d' % kv for kv in sorted(kills.items())) or '-', len(surv))), gset


def ledger_total():
    tot = 0.0
    for fn in glob.glob(os.path.join(RES, 'cpu_*.txt')):
        with open(fn) as fh:
            for line in fh:
                if line.strip() and not line.startswith('#'):
                    tot += float(line.split()[0])
    return tot


def run(tag, w, nw, cap, tlim, Ms):
    os.makedirs(RES, exist_ok=True)
    mhi = max(Ms)
    spf = list(range(mhi + 1))
    for i in range(2, int(mhi ** 0.5) + 1):
        if spf[i] == i:
            for j in range(i * i, mhi + 1, i):
                if spf[j] == j:
                    spf[j] = i
    mine = [M for k, M in enumerate(Ms) if k % nw == w]
    logf = os.path.join(RES, 'log_%s_w%d.txt' % (tag, w))
    survf = os.path.join(RES, 'surv_%s_w%d.txt' % (tag, w))
    cpuf = os.path.join(RES, 'cpu_%s_w%d_%d.txt' % (tag, w, int(time.time())))
    T0 = time.process_time()
    base = ledger_total()
    st = Counter()
    sf_shared = None if SURV_PER_M else open(survf, 'a')
    with open(logf, 'a') as fh:
        fh.write('# %s invocation %s cap %.0f tlim %.0f ledger_before %.1f M=%s\n' % (
            tag, time.ctime(), cap, tlim, base, ','.join(map(str, mine))))
        for M in mine:
            if ledger_total() > cap:
                fh.write('# CAP reached before M %d\n' % M)
                break
            sf = sf_shared or open(os.path.join(RES, 'surv_%s_M%d.txt' % (tag, M)), 'w')
            w1 = time.time()
            t1 = time.process_time()
            out = []
            try:
                res, gset = check_M_low(M, spf, st, out, tlim, t1)
            except Deadline:
                fh.write('M %d TIMEOUT_SEARCH cpu %.2f\n' % (M, time.process_time() - t1))
                fh.flush()
                if sf is not sf_shared:
                    sf.close()
                with open(cpuf, 'w') as cf:
                    cf.write('%.1f %s\n' % (time.process_time() - T0, tag))
                continue
            t2 = time.process_time()
            hist = Counter()
            nopen = 0
            dp_timeout = False
            h10stop = None
            projskip = None
            memo = {}
            for k, A in enumerate(out):
                now = time.process_time()
                if now - t1 > tlim:
                    dp_timeout = True
                    break
                if PROJ and k >= 1000 and now - t2 >= 120:
                    est = (t2 - t1) + (now - t2) * len(out) / k
                    if est > tlim:
                        projskip = est
                        break
                H, stage = staged_memo(list(A), M, memo) if MEMO else NFS.staged(list(A), M)
                hist['H%d@s%d' % (H, stage)] += 1
                if H >= 10:
                    nopen += 1
                sf.write('SURV %d H %d stage %d : %s\n' % (M, H, stage, ' '.join(map(str, A))))
                if H >= 10 and STOP_H10:
                    with open(os.path.join(RES, 'h10_%s_M%d.txt' % (tag, M)), 'a') as hf:
                        hf.write('S %s\n' % ' '.join(map(str, A)))
                    h10stop = (k + 1, len(out))
                    break
            t3 = time.process_time()
            if sf is not sf_shared:
                sf.close()
            if res == 'NOSTRUCT':
                verdict = 'SETTLED(NOSTRUCT)'
            elif h10stop:
                verdict = 'OPEN_H10_STOPPED(%d/%d)' % h10stop
            elif projskip:
                verdict = 'SKIP_EST(%.0f s; %d/%d done)' % (projskip, sum(hist.values()), len(out))
            elif dp_timeout:
                verdict = 'INCOMPLETE_DP(%d/%d)' % (sum(hist.values()), len(out))
            else:
                verdict = 'SETTLED' if nopen == 0 else 'OPEN(%d)' % nopen
            fh.write('M %d G=%s %s | zv %s | search %.2f dp %.2f | %s%s\n' % (
                M, ','.join(map(str, sorted(gset))) or '-', res,
                ','.join('%s:%d' % kv for kv in sorted(hist.items())) or '-', t2 - t1, t3 - t2, verdict,
                (' | wall %.1f' % (time.time() - w1)) if SURV_PER_M else ''))
            fh.flush()
            if sf_shared:
                sf.flush()
            with open(cpuf, 'w') as cf:
                cf.write('%.1f %s\n' % (time.process_time() - T0, tag))
        fh.write('# end %s cpu %.1f\n' % (time.ctime(), time.process_time() - T0))
    if sf_shared:
        sf_shared.close()
    with open(cpuf, 'w') as cf:
        cf.write('%.1f %s\n' % (time.process_time() - T0, tag))


MEMO = os.environ.get('LOWSCOPE_MEMO', '1') == '1'


def cmp(survfile, nsamp, seed):
    """dp_memo-based staged == NFS.staged on a random sample of logged survivors (memo shared within each M)"""
    import random
    rng = random.Random(seed)
    rows = [l.split() for l in open(survfile) if l.startswith('SURV')]
    rows = rng.sample(rows, min(nsamp, len(rows)))
    rows.sort(key=lambda r: int(r[1]))
    memo, curM, bad = {}, None, 0
    t0 = time.process_time()
    for r in rows:
        M = int(r[1])
        if M != curM:
            memo, curM = {}, M
        A = [int(x) for x in r[7:]]
        a = staged_memo(A, M, memo)
        b = NFS.staged(A, M)
        logged = (int(r[3]), int(r[5]))
        if a != b or a != logged:
            bad += 1
            print('MISMATCH', M, A, a, b, logged)
    print('# cmp %s n=%d seed=%d mismatches %d cpu %.1f' % (os.path.basename(survfile), len(rows), seed, bad,
                                                           time.process_time() - t0))


if __name__ == '__main__':
    mode = sys.argv[1]
    if mode == 'cmp':
        cmp(sys.argv[2], int(sys.argv[3]), int(sys.argv[4]))
    elif mode == 'count':
        # search only (no DP), for cost estimates / ordering: M |C| |Z| survivors search-cpu
        Ms = [int(x) for x in sys.argv[3:]]
        tl = float(sys.argv[2])
        mh = max(Ms)
        spf = list(range(mh + 1))
        for i in range(2, int(mh ** 0.5) + 1):
            if spf[i] == i:
                for j in range(i * i, mh + 1, i):
                    if spf[j] == j:
                        spf[j] = i
        for M in Ms:
            t1 = time.process_time()
            out = []
            try:
                res, gset = check_M_low(M, spf, Counter(), out, tl, t1)
            except Deadline:
                print('COUNT %d TIMEOUT_SEARCH cpu %.2f' % (M, time.process_time() - t1), flush=True)
                continue
            print('COUNT %d %s surv %d search %.2f' % (M, res, len(out), time.process_time() - t1), flush=True)
    elif mode == 'gs':
        for M in range(int(sys.argv[2]), int(sys.argv[3]) + 1):
            print(M, gs7(M))
    elif mode == 'run':
        run(sys.argv[2], int(sys.argv[3]), int(sys.argv[4]), float(sys.argv[5]), float(sys.argv[6]),
            [int(x) for x in sys.argv[7:]])
    elif mode == 'range':
        lo, hi = int(sys.argv[7]), int(sys.argv[8])
        run(sys.argv[2], int(sys.argv[3]), int(sys.argv[4]), float(sys.argv[5]), float(sys.argv[6]),
            list(range(hi, lo - 1, -1)))
