#!/usr/bin/env python3
"""r52_xcheck_claude.py -- R52 sanity checks of the referee's own tools (not of the lemmas):
  (1) r52_lib.exact_h_all against R40's subset enumeration h_enum and R40's all_h (lab exact checkers);
  (2) the 'full D only' control on Entry 187's counterexample S = {3, 6, 9, 18, 21}, T = {6, 18};
  (3) r52_lib.dp against the lab's l3_zv_claude.dp (mode 'zv') on random small sets, base on/off.
usage: r52_xcheck_claude.py ALLOT
"""
import sys, os, random
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import r52_lib_claude as R
import r52_ledger_claude as LG
import r40_check_claude as Q
import l3_zv_claude as Z

LG.start('xcheck', float(sys.argv[1]))
rng = random.Random(7)
bad = cnt = 0
for _ in range(300):
    L = rng.randint(6, 16)
    n = rng.randint(2, 4)
    A = tuple(sorted(rng.sample(range(2, L), n - 1) + [L]))
    x = rng.randrange(0, 300)
    h = R.exact_h_all(A, x, L)
    g = Q.all_h(A, x, L)
    for mask in range(1, 1 << n):
        S = [A[i] for i in range(n) if mask >> i & 1]
        he = Q.h_enum(S, x, L)
        cnt += 1
        if he != h[mask] or g[mask] != h[mask]:
            bad += 1
            print('MISMATCH', A, x, S, he, g[mask], h[mask])
print('XCHECK exact_h subsets', cnt, 'mismatches', bad)

S = (3, 6, 9, 18, 21)
fa = [R.factor(a) for a in S]
L = 21
idx = list(range(5))
T = (1, 3)
rest = 31 & ~(1 << 1) & ~(1 << 3)
found = 0
for x in range(0, 3000):
    h = R.exact_h_all(S, x, L)
    hr = h[rest]
    c2 = R.pv_cost(fa, idx, T, hr, L, fullD_only=True)
    if h[31] > hr + c2:
        found += 1
        if found <= 2:
            print('FULLD_FAIL x', x, 'h', h[31], 'h(S-T)', hr, 'cPV', R.pv_cost(fa, idx, T, hr, L), 'cfullD', c2)
print('XCHECK fullD control fails on {3,6,9,18,21},T={6,18}: windows', found, 'of 3000')

mism = tot = 0
for _ in range(400):
    L = rng.randint(10, 60)
    n = rng.randint(3, 6)
    A = tuple(sorted(rng.sample(range(2, L), n - 1) + [L]))
    for base in (True, False):
        mine = R.dp(A, L, peels=(2, 3, 4), base=base)
        lab = Z.dp(list(A), L, (2, 3, 4), 'zv', base)
        tot += 1
        if any(mine[m] != lab[m] for m in mine):
            mism += 1
            print('DP MISMATCH', A, base, [(m, mine[m], lab[m]) for m in mine if mine[m] != lab[m]][:3])
print('XCHECK dp vs l3_zv_claude.dp: sets x base', tot, 'mismatching', mism)
print('# cpu %.1f' % LG.cpu())
