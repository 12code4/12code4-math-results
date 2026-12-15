#!/usr/bin/env python3
"""Ledger for the 389 undecided g(9) middle-band cases (Claude, 2026-12-14).
For each line of undecided_sets_rev.txt / undecided_D_rev.txt, collect the result of the first exact
checker (g7f_window2, by demand vector) and the second (hbox_check_claude, by SET index, with the
printed factorisation of prod A compared to the set itself).  Prints a summary and the missing lines."""
import glob, os, re, sys
from collections import Counter
D = sys.argv[1] if len(sys.argv) > 1 else '.'
sets = [list(map(int, l.split())) for l in open(os.path.join(D, 'undecided_sets_rev.txt')) if l.strip()]
dl = [tuple(l.split('#')[0].split()) for l in open(os.path.join(D, 'undecided_D_rev.txt')) if l.strip()]
assert len(sets) == len(dl) == 389

def fact(A):
    c = Counter()
    for a in A:
        x, p = a, 2
        while p * p <= x:
            while x % p == 0: c[p] += 1; x //= p
            p += 1
        if x > 1: c[x] += 1
    return c

for i, (A, d) in enumerate(zip(sets, dl)):   # the two lists describe the same case
    c = fact(A); dv = d[2:]
    assert d[0] == 'D' and int(d[1]) == max(A), i
    assert {int(dv[j]): int(dv[j + 1]) for j in range(0, len(dv), 2)} == dict(c), i

first = {}   # line -> set of verdicts
key2lines = {}
for i, d in enumerate(dl): key2lines.setdefault(d, []).append(i + 1)
for f in sorted(glob.glob(os.path.join(D, 'w2_*')) + glob.glob(os.path.join(D, '*/w2_*')) + glob.glob(os.path.join(D, '*/d_line_*'))):
    if not f.endswith('.txt'): continue
    for l in open(f):
        t = l.split()
        if 'D' not in t: continue
        j = t.index('D')
        ks = [x for x in ('OK', 'FAIL', 'CAP', 'ERROR') if x in t]
        if not ks: continue
        k = min(t.index(x) for x in ks)
        for ln in key2lines.get(tuple(t[j:k]), []): first.setdefault(ln, set()).add(t[k])

# second checker: (file glob, first global line of SET 0)
src2 = [('hbox_T12_lines3_100.txt', 3), ('hbox_T12_lines13_100.txt', 13), ('hbox_T12_line12.txt', 12),
        ('lead_line12/hbox_line12.txt', 12), ('hbox_T12_auto_line1.txt', 1), ('hbox_T12_auto_line2.txt', 2),
        ('hbox_101_245/hbox_merged_101_245.txt', 101), ('hbox_246_389_p*.txt', 246),
        ('lead_33_66/hbox_33_66_p*.txt', 33), ('hbox_67_100_p*.txt', 67)]
second = {}
def add2(ln, M, Nstr, verdict):
    A = sets[ln - 1]
    assert M == max(A), (ln, M)
    c = fact(A)
    got = {int(p): int(e) for p, e in re.findall(r'(\d+)\^(\d+)', Nstr)}
    assert got == dict(c), (ln, Nstr)
    second.setdefault(ln, set()).add(verdict)
for pat, base in src2:
    for f in glob.glob(os.path.join(D, pat)):
        for l in open(f):
            m = re.match(r'SET (\d+) M (\d+) N=(\S+)', l)
            if not m: continue
            v = 'FAIL' if 'FAIL' in l else ('OK' if ' OK' in l else None)
            if v: add2(base + int(m.group(1)), int(m.group(2)), m.group(3), v)
f = os.path.join(D, 'hbox_T12_lines1_2.txt')
for l in open(f):
    m = re.match(r'line(\d) SET 0 M (\d+) N=(\S+)', l)
    if m: add2(int(m.group(1)), int(m.group(2)), m.group(3), 'FAIL' if 'FAIL' in l else 'OK')

for name, R in (('first (g7f_window2)', first), ('second (hbox)', second)):
    v = Counter(x for s in R.values() for x in s)
    miss = [ln for ln in range(1, 390) if ln not in R]
    bad = [ln for ln, s in R.items() if s != {'OK'}]
    print(f'{name}: lines with a verdict {len(R)}/389, verdicts {dict(v)}, not all-OK {bad}, missing {miss}')
