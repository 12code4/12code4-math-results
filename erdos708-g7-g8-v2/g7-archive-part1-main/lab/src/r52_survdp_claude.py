#!/usr/bin/env python3
"""r52_survdp_claude.py -- R52: re-decide a stratified sample of the low-range survivors (results/low_scope_claude/
surv_*.txt.gz, Entry 202) with the referee's own Theorem ZV DP (r52_lib.dp, staged peels (), (2,), (2,3), (2,3,4),
base g(1..6) as in the lane, and also with NO base bounds).  Every set with logged H = 9, every set needing a peel,
and a random sample of the rest, until the budget is spent.
usage: r52_survdp_claude.py ALLOT SEED
"""
import sys, os, gzip, glob, random
from collections import Counter
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import r52_lib_claude as R
import r52_ledger_claude as LG

LG.start('survdp', float(sys.argv[1]))
rng = random.Random(int(sys.argv[2]))
rows = []
seen = set()
for fn in sorted(glob.glob(os.path.join(HERE, '..', 'results', 'low_scope_claude', 'surv_*.txt.gz'))):
    with gzip.open(fn, 'rt') as fh:
        for line in fh:
            if not line.startswith('SURV'):
                continue
            a, b = line.split(':')
            f = a.split()
            M, H, stage = int(f[1]), int(f[3]), int(f[5])
            A = tuple(int(v) for v in b.split())
            if (M, A) in seen:
                continue
            seen.add((M, A))
            rows.append((M, H, stage, A))
hard = [r for r in rows if r[2] > 0]
rest = [r for r in rows if r[2] == 0]
rng.shuffle(hard)
rng.shuffle(rest)
order = hard[:300] + rest
print('# rows (unique) %d, needing a peel %d' % (len(rows), len(hard)))
st = Counter()
for M, H, stage, A in order:
    if LG.budget_left() <= 0:
        break
    full = (1 << 7) - 1
    mine = 99
    for peels in ((), (2,), (2, 3), (2, 3, 4)):
        mine = min(mine, R.dp(A, M, peels, base=True)[full])
        if mine <= 9:
            break
    st['sets'] += 1
    st['logH%d' % H] += 1
    if stage > 0:
        st['peel_sets'] += 1
    if mine != H:
        st['MISMATCH'] += 1
        print('MISMATCH', M, A, 'logged', H, 'mine', mine)
    if mine > 9:
        st['ABOVE9'] += 1
    if st['sets'] % 5 == 0:
        nb = R.dp(A, M, (2, 3, 4), base=False)[full]
        st['nobase_checked'] += 1
        if nb > 9:
            st['NOBASE_ABOVE9'] += 1
            print('NOBASE >9', M, A, nb)
for k in sorted(st):
    print('SURV %s %d' % (k, st[k]))
print('# cpu %.1f' % LG.cpu())
