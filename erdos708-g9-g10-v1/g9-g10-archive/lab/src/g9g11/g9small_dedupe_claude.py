"""Erdos #708 (2026-12-13, Claude): reduce search leaves to demand vectors for the exact checkers.

h(A, I) depends only on M = |I| and e = v(prod A); it is non-decreasing in e and non-increasing in
the window length (a longer window contains a window of length M').  So "h <= T on every window"
for (M', e') implies it for every (M, e) with M >= M' and e <= e' pointwise.
Input: leaves "L M a_1 .. a_n".  Writes
   <prefix>_reps.txt   one representative set per distinct (M, e)      ("a_1 .. a_n")
   <prefix>_D.txt      the same as demand lines for g7f_window2       ("D M p e ... # set")
   <prefix>_anti.txt   representatives of the antichain (maximal (M, e) under the order above)
   <prefix>_anti_D.txt
usage: python3 -I g9small_dedupe_claude.py leaves.txt prefix
"""
import sys
from collections import Counter
src, pre = sys.argv[1], sys.argv[2]
def fac(x):
    f = Counter(); p = 2
    while p * p <= x:
        while x % p == 0: f[p] += 1; x //= p
        p += 1
    if x > 1: f[x] += 1
    return f
F = {}
reps = {}
nleaf = 0
for l in open(src):
    if not l.startswith('L '): continue
    t = list(map(int, l.split()[1:])); M, A = t[0], t[1:]
    assert max(A) == M
    nleaf += 1
    e = Counter()
    for a in A:
        if a not in F: F[a] = fac(a)
        e.update(F[a])
    reps.setdefault((M, tuple(sorted(e.items()))), A)
keys = sorted(reps, key=lambda k: (k[0], k[1]))
def dom(k1, k2):   # k1 = (M, e) implied by k2 (k2 OK => k1 OK)
    if k2[0] > k1[0]: return False
    e2 = dict(k2[1])
    return all(e2.get(p, 0) >= v for p, v in k1[1])
anti = []
byM = sorted(keys, key=lambda k: (k[0], -sum(v for _, v in k[1])))
for k in keys:
    if any(k2 != k and dom(k, k2) for k2 in keys if k2[0] <= k[0]): continue
    anti.append(k)
def dline(k):
    return "D %d " % k[0] + ' '.join("%d %d" % pe for pe in k[1]) + " # " + ' '.join(map(str, reps[k]))
for name, lst in (("", keys), ("_anti", anti)):
    with open(pre + name + "_reps.txt", "w") as f:
        for k in lst: f.write(' '.join(map(str, reps[k])) + "\n")
    with open(pre + name + "_D.txt", "w") as f:
        for k in lst: f.write(dline(k) + "\n")
print(f"leaves {nleaf}  distinct (M,e) {len(keys)}  antichain {len(anti)}")
