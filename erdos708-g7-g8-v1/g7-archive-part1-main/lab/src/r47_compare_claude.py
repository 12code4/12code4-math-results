#!/usr/bin/env python3
"""r47_compare_claude.py -- referee R47 of Entry 196 (Claude Opus 5.5 agent, 2026-11-28).  stdlib only.

  logs C RESDIR            parse run_c{C}_s26_w*.log of Entry 196: check that the CHUNK lines cover every type index
                           exactly once, report the outcome-code histogram, FAILTYPE lines, and which implementation
                           (original / fast / unattributed) produced each chunk
  cmp C RESDIR MYOUT...    compare r47_typedp_claude outputs (idx code H0 stage) with the logged outcome codes
"""
import sys, os, glob, re
from collections import Counter

NTYPES = {0: 2, 1: 55, 2: 1030, 3: 12815, 4: 86790, 5: 303002, 6: 500385, 7: 316075}


def parse(c, resdir):
    code = {}
    impl = {}
    dup = 0
    fails = []
    for fn in sorted(glob.glob(os.path.join(resdir, 'run_c%d_s26_w*.log' % c))):
        nw = int(fn.rsplit('of', 1)[1].split('.')[0])
        cur = 'unattributed'
        with open(fn) as fh:
            for line in fh:
                if line.startswith('# invocation: implementation'):
                    cur = 'fast' if 'fast' in line else 'original'
                elif line.startswith('FAILTYPE'):
                    fails.append(line.strip()[:120])
                elif line.startswith('CHUNK'):
                    _, i0, n, cpu, codes = line.split()
                    assert len(codes) == int(n)
                    for t, ch in enumerate(codes):
                        i = int(i0) + t * nw
                        if i in code:
                            dup += 1
                        code[i] = ch
                        impl[i] = cur
    return code, impl, dup, fails


def mode_logs(c, resdir):
    code, impl, dup, fails = parse(c, resdir)
    n = NTYPES[c]
    missing = [i for i in range(n) if i not in code]
    extra = [i for i in code if not 0 <= i < n]
    print('c %d: indices %d of %d, missing %d, out of range %d, duplicates %d, codes %s, by implementation %s, '
          'FAILTYPE lines %d' % (c, len(code), n, len(missing), len(extra), dup, dict(sorted(Counter(code.values()).items())),
                                 dict(sorted(Counter(impl.values()).items())), len(fails)))
    for f in fails:
        print('   ', f)


def mode_cmp(c, resdir, outs):
    code, impl, dup, fails = parse(c, resdir)
    st = Counter()
    hist = Counter()
    mism = 0
    for fn in outs:
        with open(fn) as fh:
            for line in fh:
                if line.startswith('#'):
                    continue
                idx, mc, h0, stg = line.split()
                idx = int(idx)
                ref = code[idx]
                mine = mc if mc != 'R' else 'R'
                ok = (mine == ref) or (mine == 'R' and ref in 'BF')
                st['types'] += 1
                st['impl_' + impl[idx]] += 1
                hist['H%s_stage%s' % (mc, stg)] += 1
                if not ok:
                    mism += 1
                    print('MISMATCH c %d idx %d mine %s (H0 %s stage %s) log %s impl %s' % (c, idx, mc, h0, stg, ref,
                                                                                         impl[idx]))
    print('# cmp c %d: %s, mismatches %d, my histogram %s' % (c, dict(sorted(st.items())), mism,
                                                            dict(sorted(hist.items()))))


if __name__ == '__main__':
    if sys.argv[1] == 'logs':
        mode_logs(int(sys.argv[2]), sys.argv[3])
    else:
        mode_cmp(int(sys.argv[2]), sys.argv[3], sys.argv[4:])
