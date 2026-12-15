"""Referee 2: every representative must appear with OK in each checker's stored output.
g7f_window2 lines: 'D M p e ... OK nodes t=..' (compared as (M, demand)); hexact lines: 'a_1 .. a_n OK nodes=..'.
usage: python3 outputs_referee2.py repfile w2files(comma) hexfiles(comma)"""
import sys
from collections import Counter
def fac(x):
    f = Counter(); p = 2
    while p * p <= x:
        while x % p == 0: f[p] += 1; x //= p
        p += 1
    if x > 1: f[x] += 1
    return f
rep = [tuple(map(int, l.split())) for l in open(sys.argv[1]) if l.strip()]
def dem(A):
    e = Counter()
    for a in A: e.update(fac(a))
    return (max(A), tuple(sorted(e.items())))
w2 = {}; w2bad = 0; w2n = 0
for f in sys.argv[2].split(','):
    if not f: continue
    for l in open(f):
        t = l.split()
        if not t or t[0] != 'D': continue
        w2n += 1
        i = t.index('OK') if 'OK' in t else None
        if i is None: w2bad += 1; print("w2 non-OK:", l.strip()); continue
        nums = list(map(int, t[2:i]))
        key = (int(t[1]), tuple(sorted(zip(nums[0::2], nums[1::2]))))
        w2[key] = w2.get(key, 0) + 1
hx = {}; hxbad = 0; hxn = 0
for f in sys.argv[3].split(','):
    if not f: continue
    for l in open(f):
        t = l.split()
        if not t: continue
        hxn += 1
        A = tuple(int(x) for x in t if x.isdigit())
        if 'OK' not in t: hxbad += 1; print("hex non-OK:", l.strip()); continue
        hx[A] = hx.get(A, 0) + 1
miss_w2 = sum(1 for A in rep if dem(A) not in w2)
miss_hx = sum(1 for A in rep if A not in hx)
print("%s: reps %d | g7f lines %d, non-OK %d, reps without OK line %d | hexact lines %d, non-OK %d, reps without OK line %d"
      % (sys.argv[1].split('/')[-1], len(rep), w2n, w2bad, miss_w2, hxn, hxbad, miss_hx))
