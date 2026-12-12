#!/usr/bin/env python3
"""Compare the CERT/LOW lines of referee recomputations with the committed start files, bit for bit
(referee of 4.6.12 W = 35, machine 3, 2026-11-28).
Usage: python3 cmp_rows.py COMMITTED_PREFIX FILE [FILE ...]   (COMMITTED_PREFIX + '<i>.txt' is the committed start
file of class i; the class of each FILE is read from its '--starts i' command line)."""
import re, sys


def lines(fn):
    d, xc = {}, None
    for l in open(fn):
        t = l.split()
        if t and t[0] in ('CERT', 'LOW'):
            d[(t[0], int(t[1]), int(t[2]), int(t[3]))] = ' '.join(t[4:])
        elif t and t[0] == 'XC':
            xc = t[1]
    return d, xc


pre, files = sys.argv[1], sys.argv[2:]
tot = same = 0
for fn in files:
    i = int(re.search(r'--starts (\d+)', open(fn).readline()).group(1))
    mine, x1 = lines(fn)
    ref, x2 = lines(f'{pre}{i}.txt')
    assert x1 == x2, ('different x', fn)
    diff = [k for k in mine if ref.get(k) != mine[k]]
    Ws = sorted({k[2] for k in mine})
    tot += len(mine); same += len(mine) - len(diff)
    print(f'class {i:2d}: {len(mine)} lines (spans {Ws[0] if Ws else "-"}..{Ws[-1] if Ws else "-"}), '
          f'{len(mine) - len(diff)} bit-identical to the committed file' + (f'; DIFFER: {diff}' if diff else ''))
print(f'>>> {same}/{tot} lines bit-identical')
sys.exit(0 if same == tot else 1)
