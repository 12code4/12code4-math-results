"""Erdős #708, g(9)-g(11) relay (2026-12-13).  Reduce a residue list to representatives.
h(A, I) depends on A only through e(A) = (v_p(prod A))_p and on |I| (Entry 0 §1), it is
nondecreasing in e (a cover of e' >= e covers e) and nonincreasing in the window length L (a window
of length L contains one of length L' <= L... used only through: max over windows of length L of h
for demand e is <= the same for any L' <= L, since every window of length L contains a window of
length L', and h of the sub-window is >= h of the window).
So (M, e) is dominated by (M', e') when M' <= M and e <= e' componentwise; only undominated pairs
need an exact check.  Input: lines 'R M a_1 .. a_n tv=..' (gx_tv_claude.c).  Output: one
representative set per undominated (M, e), as 'a_1 .. a_n', and a summary on stderr."""
import sys
from collections import defaultdict
def fac(x):
    f = {}; p = 2
    while p * p <= x:
        while x % p == 0: f[p] = f.get(p, 0) + 1; x //= p
        p += 1
    if x > 1: f[x] = f.get(x, 0) + 1
    return f
cache = {}
def F(x):
    if x not in cache: cache[x] = fac(x)
    return cache[x]
groups = {}; nlines = 0
for line in sys.stdin:
    t = line.split()
    if not t or t[0] != 'R': continue
    A = tuple(int(x) for x in t[2:] if not x.startswith('tv'))
    M = A[-1]; e = defaultdict(int); nlines += 1
    for a in A:
        for p, k in F(a).items(): e[p] += k
    key = (M, tuple(sorted(e.items())))
    if key not in groups: groups[key] = A
print("# lines %d distinct (M,e) %d" % (nlines, len(groups)), file=sys.stderr)
keys = list(groups)
primes = sorted({p for _, e in keys for p, _ in e})
vec = {k: (k[0], tuple(dict(k[1]).get(p, 0) for p in primes)) for k in keys}
# dominance: k dominated by k2 if M2 <= M and e <= e2, k != k2
keys.sort(key=lambda k: (-sum(vec[k][1]), vec[k][0]))
kept = []
for k in keys:
    M, e = vec[k]
    if any(M2 <= M and all(x <= y for x, y in zip(e, e2)) for M2, e2 in (vec[j] for j in kept)): continue
    kept.append(k)
print("# undominated %d" % len(kept), file=sys.stderr)
for k in sorted(kept, key=lambda k: k[0]):
    print(*groups[k])
