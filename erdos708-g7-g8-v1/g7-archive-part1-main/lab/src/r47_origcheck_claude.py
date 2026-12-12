#!/usr/bin/env python3
"""r47_origcheck_claude.py -- referee R47 of Entry 196 (Claude Opus 5.5 agent, 2026-11-28).  stdlib only.

Re-decides a sample of c = 5..7 types with the ORIGINAL type DP of Entry 193 (src/largeM_types_claude.py, the
`kv` without the memoised replacement of largeM2_fast_claude.py; the environment variable LARGEM_FAST must be
unset) and compares the outcome code with the code logged by Entry 196's runs, restricted to chunks produced by
the fast implementation.  This is a check of fast-versus-original on c = 5..7, where Entry 196 compared them only
for c <= 4.

usage: r47_origcheck_claude.py C COMPACT MYOUT NRAND NPEEL SEED RESDIR
  samples NRAND fast-produced types uniformly and NPEEL fast-produced types that needed pair peels (stage 1 in
  MYOUT, the r47_typedp output), and prints one line per type plus a summary.
"""
import sys, os, random, time
assert not os.environ.get('LARGEM_FAST')
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import largeM2_run_claude as R          # imports largeM_types_claude unchanged (original kv)
import r47_compare_claude as CMP
from collections import Counter


def main():
    c, compact, myout, nrand, npeel, seed, resdir = sys.argv[1], sys.argv[2], sys.argv[3], int(sys.argv[4]), \
        int(sys.argv[5]), int(sys.argv[6]), sys.argv[7]
    c = int(c)
    assert R.IMPL == 'original'
    code, impl, _, _ = CMP.parse(c, resdir)
    fast = [i for i in code if impl[i] == 'fast']
    stage1 = []
    with open(myout) as fh:
        for line in fh:
            if line.startswith('#'):
                continue
            w = line.split()
            if w[3] == '1' and impl[int(w[0])] == 'fast':
                stage1.append(int(w[0]))
    rng = random.Random(seed)
    pick = set(rng.sample(fast, min(nrand, len(fast)))) | set(rng.sample(stage1, min(npeel, len(stage1))))
    types = {}
    with open(compact) as fh:
        for line in fh:
            w = line.split()
            i = int(w[0])
            if i in pick:
                v = list(map(int, w[2:]))
                types[i] = (int(w[1]), [((v[3 * t], v[3 * t + 1]), v[3 * t + 2]) for t in range(7)])
    t0 = time.process_time()
    st = Counter()
    for i in sorted(pick):
        k, elems = types[i]
        o = R.outcome(k, elems, 26)
        st['n'] += 1
        st['stage1_sample' if i in stage1 else 'rand_sample'] += 1
        if o != code[i]:
            st['MISMATCH'] += 1
            print('MISMATCH', c, i, k, elems, 'original', o, 'log(fast)', code[i])
        st['code_' + o] += 1
    print('# origcheck c %d: %s, cpu %.1f s' % (c, dict(sorted(st.items())), time.process_time() - t0))


if __name__ == '__main__':
    main()
