#!/usr/bin/env python3
"""r47_lanecheck_claude.py -- referee R47 of Entry 196 (Claude Opus 5.5 agent, 2026-11-28).  stdlib only.

Cross-check of r47_typedp_claude.c against the lane's type DP (src/largeM_types_claude.py with the memoised kv of
src/largeM2_fast_claude.py, outcome codes as in largeM2_run_claude.outcome) at an arbitrary floor parameter, on a
sample: NRAND uniform types plus NPEEL types that needed pair peels in MYOUT.  Used for the sigma1 = 8 extension.

usage: r47_lanecheck_claude.py COMPACT MYOUT SIGMA1 NRAND NPEEL SEED
"""
import sys, os, random, time
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import largeM2_run_claude as R
import largeM2_fast_claude          # replaces largeM_types_claude.kv by the tested memoised version
from collections import Counter


def main():
    compact, myout, s1, nrand, npeel, seed = sys.argv[1], sys.argv[2], int(sys.argv[3]), int(sys.argv[4]), \
        int(sys.argv[5]), int(sys.argv[6])
    mine = {}
    with open(myout) as fh:
        for line in fh:
            if not line.startswith('#'):
                w = line.split()
                mine[int(w[0])] = (w[1], w[3])
    rng = random.Random(seed)
    allidx = sorted(mine)
    peel = [i for i in allidx if mine[i][1] != '0']
    pick = set(rng.sample(allidx, min(nrand, len(allidx)))) | set(rng.sample(peel, min(npeel, len(peel))))
    types = {}
    with open(compact) as fh:
        for line in fh:
            w = line.split()
            i = int(w[0])
            if i in pick:
                v = list(map(int, w[2:]))
                types[i] = (int(w[1]), [((v[3 * t], v[3 * t + 1]), v[3 * t + 2]) for t in range(7)])
    st = Counter()
    t0 = time.process_time()
    for i in sorted(pick):
        k, el = types[i]
        o = R.outcome(k, el, s1)
        m = mine[i][0]
        st['n'] += 1
        st['lane_' + o] += 1
        if not (o == m or (m == 'R' and o in 'BF')):
            st['MISMATCH'] += 1
            print('MISMATCH', i, k, el, 'lane', o, 'mine', m)
    print('# lanecheck %s sigma1 %d: %s, cpu %.1f s' % (os.path.basename(compact), s1, dict(sorted(st.items())),
                                                        time.process_time() - t0))


if __name__ == '__main__':
    main()
