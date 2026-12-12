#!/usr/bin/env python3
"""r48_cmp_claude.py -- compare largeM3 'mid' logs (Entry 197) with r48_ms_check_claude 'mid' output, per M.
usage: r48_cmp_claude.py THEIRS1,THEIRS2 MINE1,MINE2 MLO MHI
Compares, for every M in [MLO, MHI]: ST form (NOSTRUCT or not), |C|, |Z|, #seeds (beta(M) = 2), #6-sets after the
SM filter (their 'leaves'), #survivors."""
import re, sys

theirs = {}
for fn in sys.argv[1].split(','):
    for line in open(fn):
        if not line.startswith('M '):
            continue
        t = line.split()
        M = int(t[1])
        if t[2] == 'NOSTRUCT':
            theirs[M] = ('NS',)
            continue
        C = int(re.search(r'\|C\|=(\d+)', line).group(1))
        Z = int(re.search(r'\|Z\|=(\d+)', line).group(1))
        m = re.search(r'seeds=(\d+)', line)
        s = int(m.group(1)) if m else (0 if t[2] == 'NOSEED' else -1)
        m = re.search(r'leaves=(\d+)', line)
        lv = int(m.group(1)) if m else 0
        m = re.search(r'surv=(\d+)', line)
        sv = int(m.group(1)) if m else 0
        theirs[M] = (C, Z, s, lv, sv)
mine = {}
for fn in sys.argv[2].split(','):
    for line in open(fn):
        if not line.startswith('M '):
            continue
        t = line.split()
        M, beta, C, Z, s = int(t[1]), int(t[3]), int(t[5]), int(t[7]), int(t[9])
        clsm, sv = int(t[14]), int(t[18])
        mine[M] = (C, Z, s if beta == 2 else -1, clsm, sv)
lo, hi = int(sys.argv[3]), int(sys.argv[4])
mm = nst = 0
for M in range(lo, hi + 1):
    a, b = theirs.get(M), mine.get(M)
    if a is None:
        print('missing in theirs', M)
        mm += 1
        continue
    if a == ('NS',):
        if b is not None:
            print('mismatch NOSTRUCT', M, b)
            mm += 1
        continue
    nst += 1
    if a != b:
        print('mismatch', M, 'theirs', a, 'mine', b)
        mm += 1
print('# compared %d M in [%d, %d]; %d of ST form; mismatches %d' % (hi - lo + 1, lo, hi, nst, mm))
