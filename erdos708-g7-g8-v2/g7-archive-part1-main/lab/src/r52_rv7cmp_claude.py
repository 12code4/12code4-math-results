#!/usr/bin/env python3
"""r52_rv7cmp_claude.py -- R52: Theorem ZV DP against the EXACT window maximum max_I h(A, I), computed by Entry 102's
independent exact checker src/rv7_brute.c (M <= 64; all windows, via exact per-prime patterns and CRT).

usage: r52_rv7cmp_claude.py TAG ALLOT exh MLO MHI N
       r52_rv7cmp_claude.py TAG ALLOT rand SEED NSETS MLO MHI N STYLE      (STYLE mix | smooth | dense)
For every set: maxh = rv7_brute max; H0 = DP without base bounds (peels 2..4), Hb = DP with g(1..6) base bounds,
by the lab's l3_zv_claude.dp (equal to the referee's r52_lib.dp on 800 random sets, xcheck.txt), and on every 10th
set also by r52_lib.dp.  A violation is H < maxh.
"""
import sys, os, random, subprocess, itertools
from collections import Counter
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import r52_lib_claude as R
import r52_ledger_claude as LG
import l3_zv_claude as Z

BIN = os.path.join(HERE, '..', 'results', 'r52_claude', 'rv7_brute_bin')


def ensure_bin():
    if not os.path.exists(BIN):
        subprocess.check_call(['gcc', '-O2', '-o', BIN, os.path.join(HERE, 'rv7_brute.c')])


def rv7_max(sets, tlim):
    inp = ''.join(' '.join(map(str, A)) + '\n' for A in sets)
    out = subprocess.run([BIN, 'max'], input=inp, capture_output=True, text=True, timeout=tlim).stdout
    res = {}
    for line in out.splitlines():
        if 'maxh' in line:
            parts = line.split()
            k = parts.index('maxh')
            res[tuple(sorted(int(v) for v in parts[:k]))] = int(parts[k + 1])
    return res


def gen_rand(rng, nsets, mlo, mhi, n, style):
    out = set()
    tries = 0
    while len(out) < nsets and tries < 100 * nsets:
        tries += 1
        M = rng.randint(mlo, mhi)
        if style == 'smooth':
            pool = [y for y in range(2, M) if max(R.factor(y)) <= 7]
        elif style == 'dense':   # composites > M/4 (where h is largest)
            pool = [y for y in range(max(2, M // 4), M) if sum(R.factor(y).values()) >= 2]
        else:
            pool = list(range(2, M))
        if len(pool) < n - 1:
            continue
        out.add(tuple(sorted(rng.sample(pool, n - 1) + [M])))
    return sorted(out)


def main():
    tag, allot, mode = sys.argv[1], float(sys.argv[2]), sys.argv[3]
    LG.start(tag, allot)
    ensure_bin()
    if mode == 'exh':
        mlo, mhi, n = map(int, sys.argv[4:7])
        sets = [tuple(c) + (M,) for M in range(mlo, mhi + 1) for c in itertools.combinations(range(2, M), n - 1)]
        desc = 'exh M %d-%d n %d' % (mlo, mhi, n)
    else:
        seed, nsets, mlo, mhi, n = map(int, sys.argv[4:9])
        style = sys.argv[9]
        sets = gen_rand(random.Random(seed), nsets, mlo, mhi, n, style)
        desc = 'rand seed %d nsets %d M %d-%d n %d style %s' % (seed, nsets, mlo, mhi, n, style)
    st = Counter()
    hist = Counter()
    done = 0
    B = 200
    for k in range(0, len(sets), B):
        if LG.budget_left() <= 0:
            st['stopped_by_budget'] = 1
            break
        chunk = sets[k:k + B]
        try:
            mx = rv7_max(chunk, max(30, int(LG.budget_left())))
        except subprocess.TimeoutExpired:
            st['rv7_timeout_chunks'] += 1
            continue
        for j, A in enumerate(chunk):
            if A not in mx:
                st['rv7_missing'] += 1
                continue
            M = max(A)
            full = (1 << len(A)) - 1
            h0 = Z.dp(list(A), M, (2, 3, 4), 'zv', False)[full]
            hb = Z.dp(list(A), M, (2, 3, 4), 'zv', True)[full]
            if (k + j) % 10 == 0:
                st['own_dp_checked'] += 1
                if R.dp(A, M, (2, 3, 4), False)[full] != h0 or R.dp(A, M, (2, 3, 4), True)[full] != hb:
                    st['OWN_DP_MISMATCH'] += 1
                    print('OWN_DP_MISMATCH', A)
            m = mx[A]
            st['sets'] += 1
            hist[(m, h0, hb)] += 1
            if h0 < m:
                st['VIOL_H0'] += 1
                print('VIOL H0', A, m, h0)
            if hb < m:
                st['VIOL_Hb'] += 1
                print('VIOL Hb', A, m, hb)
            if h0 == m:
                st['tight_H0'] += 1
            if hb == m:
                st['tight_Hb'] += 1
            done += 1
    print('# R52 rv7cmp %s: %s; cpu %.1f s (incl. rv7 children)' % (tag, desc, LG.cpu()))
    for key in sorted(st):
        print('STAT %s %d' % (key, st[key]))
    for key in sorted(hist):
        print('HIST maxh %d H0 %d Hb %d : %d' % (key + (hist[key],)))


if __name__ == '__main__':
    main()
