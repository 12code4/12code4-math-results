#!/usr/bin/env python3
"""r52_zvbrute_claude.py -- R52: exact-h brute force of Lemma ZK, Lemma ZV, Lemma PV and the Theorem ZV DP, with
the independent implementation r52_lib_claude.py (no lab code).

usage: r52_zvbrute_claude.py TAG SEED ALLOT STYLE LLO LHI NLO NHI NWIN [EXH]
  STYLE  mix | smooth | pq      random sets (distinct integers in [2, L], max = L)
  EXH    'exh' : instead of random sets, every n-subset of [2, L] containing L for L in [LLO, LHI], n in [NLO, NHI],
         offsets x = 0 .. NWIN-1 (exhaustive small run)
rows (for every subset S of A on the window, exact h from r52_lib.exact_h_all):
  ZK   h(S) <= h(S-a) + max(1, kappa_W'(r_S(a); h(S-a)))
  ZV   h(S) <= h(S-a) + c^V(S, a; h(S-a))
  PV   h(S) <= h(S-T) + c^PV(S, T; h(S-T))     1 <= |T| <= min(|S|-1, 4)
  DP   h(A) <= H_ZV(A)  (no base bounds, peels 2..4), and h(S) <= H(S) for all S
controls (must fail somewhere): ZV+1 / PV+1 (slack + 1), PV_fullD (max over the full deficit only), ZV_fullD
"""
import sys, os, random, time
from collections import Counter
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import r52_lib_claude as R
import r52_ledger_claude as LG

PRIMES = [p for p in range(2, 200) if all(p % d for d in range(2, int(p ** 0.5) + 1))]


def rand_set(rng, style, L, n):
    if style == 'mix':
        pool = list(range(2, L))
    elif style == 'smooth':
        pool = [y for y in range(2, L) if max(R.factor(y)) <= 7]
    else:  # pq: products of two primes near sqrt(L) times small cofactors
        r = L ** 0.5
        bp = [p for p in PRIMES if 0.4 * r <= p <= 1.8 * r] or [2, 3]
        pool = sorted(set(c * p * q for p in bp for q in bp for c in (1, 2, 3, 4) if c * p * q < L))
        if len(pool) < n - 1:
            pool = list(range(2, L))
    if len(pool) < n - 1:
        return None
    return tuple(sorted(rng.sample(pool, n - 1) + [L]))


def windows(rng, A, L, nwin):
    xs = set()
    fa = R.e_of([R.factor(a) for a in A], range(len(A)))
    ps = sorted(fa)
    while len(xs) < nwin:
        if rng.random() < 0.5:
            xs.add(rng.randrange(0, 5000))
        else:
            p = rng.choice(ps)
            k = rng.randint(1, fa[p] + 1)
            m = rng.randint(1, 40)
            j = rng.randint(1, L)
            x = m * p ** k - j
            if x >= 0:
                xs.add(x)
    return sorted(xs)


def check(A, x, L, st, tight_ex):
    n = len(A)
    fa = [R.factor(a) for a in A]
    h = R.exact_h_all(A, x, L)
    Hd = R.dp(A, L, peels=(2, 3, 4), base=False)
    full = (1 << n) - 1
    for mask in range(1, full + 1):
        idx = [i for i in range(n) if mask >> i & 1]
        hs = h[mask]
        st['DPsub'] += 1
        if hs > Hd[mask]:
            st['VIOL_DPsub'] += 1
            print('VIOL DPsub', A, x, idx, hs, Hd[mask])
        if len(idx) < 2:
            continue
        for i in idx:
            hr = h[mask & ~(1 << i)]
            czk = R.zk_cost(fa, idx, i, hr, L)
            czv = R.zv_cost(fa, idx, i, hr, L)
            st['ZK'] += 1
            st['ZV'] += 1
            if hs > hr + czk:
                st['VIOL_ZK'] += 1
                print('VIOL ZK', A, x, idx, i, hs, hr, czk)
            if hs > hr + czv:
                st['VIOL_ZV'] += 1
                print('VIOL ZV', A, x, idx, i, hs, hr, czv)
            if czv < czk:
                st['ZV_lt_ZK'] += 1
                if hs == hr + czv:
                    st['ZV_tight_lt_ZK'] += 1
                    if len(tight_ex) < 5:
                        tight_ex.append(('ZV', A, x, [A[j] for j in idx], A[i], hs, hr, czv, czk))
            if czv > czk:
                st['ERR_ZV_gt_ZK'] += 1
            # controls
            if hs > hr + R.zv_cost(fa, idx, i, hr, L, slack_off=1):
                st['ctrl_ZV+1_fail'] += 1
            if hs > hr + R.zv_cost(fa, idx, i, hr, L, fullD_only=True):
                st['ctrl_ZV_fullD_fail'] += 1
        for t in range(1, min(len(idx) - 1, 4) + 1):
            import itertools
            for T in itertools.combinations(idx, t):
                rest = mask
                for i in T:
                    rest &= ~(1 << i)
                hr = h[rest]
                cpv = R.pv_cost(fa, idx, T, hr, L)
                cw = R.wp_kappa(R.e_of(fa, T), hr, L)
                st['PV'] += 1
                if hs > hr + cpv:
                    st['VIOL_PV'] += 1
                    print('VIOL PV', A, x, idx, T, hs, hr, cpv)
                if hs > hr + cw:
                    st['VIOL_Wpeel'] += 1
                    print('VIOL Wpeel', A, x, idx, T, hs, hr, cw)
                if cpv > cw:
                    st['ERR_PV_gt_W'] += 1
                if hs > hr + R.pv_cost(fa, idx, T, hr, L, slack_off=1):
                    st['ctrl_PV+1_fail'] += 1
                if hs > hr + R.pv_cost(fa, idx, T, hr, L, fullD_only=True):
                    st['ctrl_PV_fullD_fail'] += 1
    if h[full] == Hd[full]:
        st['DP_tight'] += 1
    st['windows'] += 1


def main():
    tag, seed, allot, style = sys.argv[1], int(sys.argv[2]), float(sys.argv[3]), sys.argv[4]
    llo, lhi, nlo, nhi, nwin = map(int, sys.argv[5:10])
    exh = len(sys.argv) > 10 and sys.argv[10] == 'exh'
    LG.start(tag, allot)
    rng = random.Random(seed)
    st = Counter()
    tight_ex = []
    t0 = time.time()
    stopped = False
    if exh:
        import itertools
        for L in range(llo, lhi + 1):
            for n in range(nlo, nhi + 1):
                for rest in itertools.combinations(range(2, L), n - 1):
                    A = tuple(rest) + (L,)
                    st['sets'] += 1
                    for x in range(nwin):
                        check(A, x, L, st, tight_ex)
                    if LG.budget_left() <= 0:
                        stopped = True
                        break
                if stopped:
                    break
            if stopped:
                break
    else:
        while LG.budget_left() > 0:
            L = rng.randint(llo, lhi)
            n = rng.randint(nlo, nhi)
            A = rand_set(rng, style, L, n)
            if A is None:
                continue
            st['sets'] += 1
            for x in windows(rng, A, L, nwin):
                check(A, x, L, st, tight_ex)
        stopped = True
    print('# R52 zvbrute tag %s seed %d style %s L %d-%d n %d-%d nwin %d exh %s' % (
        tag, seed, style, llo, lhi, nlo, nhi, nwin, exh))
    print('# stopped_by_budget %s cpu %.1f s wall %.1f s' % (stopped, LG.cpu(), time.time() - t0))
    for k in sorted(st):
        print('STAT %s %d' % (k, st[k]))
    for ex in tight_ex:
        print('TIGHT_EXAMPLE', ex)


if __name__ == '__main__':
    main()
