"""Erdős #708 (2026-12-13): full dominance reduction (as gx_dedupe_claude.py) with numpy, for large
lists.  Input: sets 'a_1 .. a_n' (e.g. rep_n11.txt).  (M, e) is dropped when another kept (M', e')
has M' <= M and e <= e' componentwise; see gx_dedupe_claude.py for why this is sound."""
import sys
import numpy as np
from collections import Counter
def fac(x):
    f = Counter(); p = 2
    while p * p <= x:
        while x % p == 0: f[p] += 1; x //= p
        p += 1
    if x > 1: f[x] += 1
    return f
sets = [tuple(map(int, l.split())) for l in sys.stdin if l.strip()]
es = []
for A in sets:
    e = Counter()
    for a in A: e.update(fac(a))
    es.append(e)
ps = sorted({p for e in es for p in e})
X = np.array([[A[-1]] + [e.get(p, 0) for p in ps] for A, e in zip(sets, es)], dtype=np.int64)
order = sorted(range(len(sets)), key=lambda i: (-int(X[i, 1:].sum()), int(X[i, 0])))
kept = []; K = np.zeros((0, X.shape[1]), dtype=np.int64)
for i in order:
    x = X[i]
    if K.shape[0] and np.any((K[:, 0] <= x[0]) & np.all(K[:, 1:] >= x[1:], axis=1)): continue
    kept.append(i); K = np.vstack([K, x])
print("# input %d kept %d primes %s" % (len(sets), len(kept), ps), file=sys.stderr)
for i in sorted(kept, key=lambda i: sets[i][-1]): print(*sets[i])
