"""Set-free stage for one M: the Pareto frontier of (core, k) over all 7-sets allowed by Lemma A
(notes/g7-range440-2026-11-claude.md, §5, Theorem F).

  python3 src/g7f_front.py M P0 [--query] [--T 9]

Every 7-set A with max M and h(A, I) = 10 on some window satisfies (Lemma A (a), (b), (e) and the
pair peel with M, Lemma P / Lemma PM):
  - every non-max element is composite, in (M/9, M), and {d, M} is not W'-packable at (6, 3);
  - at most one non-max element lies in (M/9, M/7]; M is composite.
For such A put core(A) = the part of prod A on primes < P0 and k(A) = number of prime factors
(with multiplicity) of prod A that are >= P0.  By Lemma PD, max_I h(A, I) <= H_M(core(A)) + k(A).
If (c, k) <= (c', k') componentwise then H(c) + k <= H(c') + k' (Lemma LCM), so it suffices to
bound H(c) + k on the Pareto-maximal pairs.  This script computes that frontier by a 0/1
knapsack DP over the pool with Pareto pruning (exact: pruning a dominated state loses nothing,
since adding the same element to two states preserves domination), prints its size and, with
--query, asks g7f_window (demand mode) whether H_M(c) <= T - k for each frontier pair.
"""
import sys, os, time, collections
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import g7f_core
import g7f_lcm as g


def pool_of(M):
    out = []
    for d in range(M // 9 + 1, M):
        if g7f_core.isprime(d) or 9 * d <= M:
            continue
        ps = tuple(sorted(g7f_core.plist(d) + g7f_core.plist(M), reverse=True))
        if g7f_core.packable(ps, M, 6, 3):
            continue
        out.append(d)
    return out


def pareto(states):
    """maximal elements of a list of int tuples (componentwise order)."""
    if not states:
        return []
    S = sorted(set(states), key=lambda s: -sum(s))
    arr = np.array(S, dtype=np.int16)
    keep = np.zeros_like(arr)
    nk = 0
    out = []
    for i in range(len(S)):
        if nk and np.any(np.all(keep[:nk] >= arr[i], axis=1)):
            continue
        keep[nk] = arr[i]
        nk += 1
        out.append(S[i])
    return out


def frontier(M, P0):
    small = [p for p in range(2, P0) if g7f_core.isprime(p)]

    def ck(d):
        f = collections.Counter(g7f_core.plist(d))
        return tuple(f.get(p, 0) for p in small) + (sum(e for p, e in f.items() if p >= P0),)
    pool = pool_of(M)
    # states[j][low] = list of vectors (core..., k)
    zero = tuple([0] * (len(small) + 1))
    st = {(0, 0): [zero]}
    for d in pool:
        low = 1 if 7 * d <= M else 0
        v = ck(d)
        for j in range(5, -1, -1):
            for l0 in (0, 1):
                if (j, l0) not in st:
                    continue
                l1 = l0 + low
                if l1 > 1:
                    continue
                new = [tuple(a + b for a, b in zip(s, v)) for s in st[(j, l0)]]
                st[(j + 1, l1)] = pareto(st.get((j + 1, l1), []) + new)
    vm = ck(M)
    fin = pareto([tuple(a + b for a, b in zip(s, vm)) for l in (0, 1) for s in st.get((6, l), [])])
    return small, pool, fin


if __name__ == '__main__':
    M, P0 = int(sys.argv[1]), int(sys.argv[2])
    T = int(sys.argv[sys.argv.index('--T') + 1]) if '--T' in sys.argv else 9
    t0 = time.time()
    small, pool, fin = frontier(M, P0)
    print('M %d P0 %d pool %d frontier %d time %.1f' % (M, P0, len(pool), len(fin), time.time() - t0), flush=True)
    hist = collections.Counter(T - s[-1] for s in fin)
    print('t histogram', sorted(hist.items()), flush=True)
    if '--query' in sys.argv:
        wins = {}
        res = collections.Counter()
        for s in sorted(fin, key=lambda s: -s[-1]):
            t = T - s[-1]
            core = s[:-1]
            if t < 1:
                res['t<1'] += 1
                print('NEG', s, flush=True)
                continue
            if t not in wins:
                wins[t] = g.Win(t)
            stt, nd, out = wins[t].check(M, small, core)
            res[stt] += 1
            if stt != 'OK':
                print(stt, 't=%d' % t, dict((p, e) for p, e in zip(small, core) if e), 'k=%d' % s[-1], flush=True)
        print('queries', dict(res), 'time %.1f' % (time.time() - t0))
